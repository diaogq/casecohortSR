#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

using Rcpp::IntegerVector;
using Rcpp::List;
using Rcpp::NumericMatrix;
using Rcpp::NumericVector;

// [[Rcpp::init]]
void casecohortSR_init(DllInfo *dll) {
    R_forceSymbols(dll, TRUE);
}

namespace {

constexpr double log_two_pi = 1.83787706640934548356;

enum class ResponseFamily { gaussian, binomial, poisson };

ResponseFamily response_family(const std::string& name) {
    if (name == "gaussian") return ResponseFamily::gaussian;
    if (name == "binomial") return ResponseFamily::binomial;
    if (name == "poisson") return ResponseFamily::poisson;
    Rcpp::stop("Unknown secondary-response family.");
}

double log_sum_exp(const std::vector<double>& values) {
    const double largest = *std::max_element(values.begin(), values.end());
    if (!std::isfinite(largest)) return largest;
    double total = 0;
    for (double value : values) total += std::exp(value - largest);
    return largest + std::log(total);
}

struct Outcome {
    double log_likelihood;
    double risk;
    double survival_score;
    double response_score;
    double variance_score;
};

Outcome outcome(ResponseFamily family, double y, double eta, double predictor,
                double cumulative, double log_variance, double inverse_sd, bool event) {
    const double risk = std::exp(eta);
    const double integrated_risk = cumulative == 0 ? 0 : cumulative * risk;
    const double log_survival = (event ? eta : 0.0) - integrated_risk;
    const double survival_score = (event ? 1.0 : 0.0) - integrated_risk;
    if (family == ResponseFamily::gaussian) {
        const double residual = (y - predictor) * inverse_sd;
        return {log_survival - 0.5 * (log_two_pi + log_variance + residual * residual),
                risk, survival_score, residual * inverse_sd,
                0.5 * (residual * residual - 1.0)};
    }
    if (family == ResponseFamily::binomial) {
        const double signed_predictor = y == 1.0 ? predictor : -predictor;
        const double small = std::exp(-std::abs(signed_predictor));
        const double error_probability = (signed_predictor >= 0.0 ? small : 1.0) / (1.0 + small);
        const double log_probability = -std::max(0.0, -signed_predictor) - std::log1p(small);
        return {log_survival + log_probability, risk, survival_score,
                y == 1.0 ? error_probability : -error_probability, 0.0};
    }

    const double rate = std::exp(predictor);
    // If exp(predictor) underflows, the log mass for a positive count
    // remains representable through the original log rate.
    const double log_probability = rate == 0.0 && y > 0.0
        ? y * predictor - std::lgamma(y + 1.0)
        : R::dpois(y, rate, true);
    return {log_survival + log_probability, risk, survival_score, y - rate, 0.0};
}

struct Likelihood;

// Accumulate curvature in one triangle. A record only needs one cumulative
// hazard coordinate. Expand that coordinate to log jumps after processing the data.
struct InformationAccumulator {
    explicit InformationAccumulator(const Likelihood& likelihood);

    void add_record(int i, int observed_point, int end, double cumulative, double predictor,
                    double inverse_sd, const std::vector<double>& x_beta,
                    const std::vector<Outcome>& outcomes, const std::vector<double>& log_prior,
                    double normalizer, const std::vector<double>& log_joint, double integrated);
    NumericMatrix finish(NumericVector theta);

private:
    static constexpr int batch_size = 64;
    const Likelihood& model;
    const bool gaussian;
    const int time_coordinate, tilt_start, compact_size, n_mass;
    NumericMatrix matrix, time_cross, component_scores;
    std::vector<int> coordinates;
    std::vector<double> time_first, time_second, weight, mean, u, d;
    std::vector<double> prior_mass, posterior_mass;
    int prior_count = 0, posterior_count = 0;

    void add(int row, int col, int end, double value);
    void add_component(int i, int j, int end, double cumulative, double predictor,
                       double inverse_sd, const Outcome& outcome, double probability,
                       bool retain_score);
    void set_tilt_score(int i, int j);
    void add_covariance(int end, int first, double sign);
    void flush_mass(const std::vector<double>& buffer, int& count, double sign);
};


// A data object lives for one fit. Indices use R's convention at the interface:
// observed = 0 indicates a missing exposure, and risk_end is a count of jumps.
struct Likelihood {
    const NumericVector y;
    const IntegerVector event, observed, risk_end;
    const NumericMatrix cheap, support, pan_weights;
    const NumericVector pan_jumps;
    const int nw, n, nx, nc, nm, dimension, nt;
    const bool drm;
    const ResponseFamily family;
    const int beta_at, variance_at, mass_at, tilt_at, size;

    Likelihood(NumericVector response, IntegerVector failure, IntegerVector exposure_index,
               IntegerVector end, NumericMatrix inexpensive, NumericMatrix support_points,
               int tilt_covariates, int event_times, NumericMatrix weights, NumericVector jumps,
               ResponseFamily model)
        : y(response), event(failure), observed(exposure_index), risk_end(end),
          cheap(inexpensive), support(support_points), pan_weights(weights), pan_jumps(jumps),
          nw(tilt_covariates), n(y.size()), nx(support.ncol()), nc(cheap.ncol()),
          nm(support.nrow()), dimension(1 + nx + nc), nt(event_times), drm(jumps.size() == 0),
          family(model), beta_at(dimension + (drm ? nt : 0)), variance_at(beta_at + dimension),
          mass_at(variance_at + (family == ResponseFamily::gaussian ? 1 : 0)),
          tilt_at(mass_at + (drm ? nm - 1 : 0)),
          size(tilt_at + (drm ? nw * nx : 0)) {}

    List invalid() const {
        return List::create(Rcpp::_["value"] = R_PosInf,
                            Rcpp::_["gradient"] = NumericVector(size));
    }

    List evaluate(NumericVector par, NumericMatrix* donor_scores = nullptr,
                  InformationAccumulator* information = nullptr) const {
        if (par.size() != size) Rcpp::stop("Incorrect parameter length.");
        const bool gaussian = family == ResponseFamily::gaussian;
        const double log_variance = gaussian ? par[variance_at] : 0.0;
        const double inverse_sd = gaussian ? std::exp(-0.5 * log_variance) : 1.0;
        if (!std::isfinite(inverse_sd) || inverse_sd == 0) return invalid();

        std::vector<double> baseline(nt + 1, 0), jumps(nt), risk_ends(nt + 1, 0);
        for (int j = 0; j < nt; ++j) {
            jumps[j] = drm ? std::exp(par[dimension + j]) : pan_jumps[j];
            if (!(jumps[j] > 0) || !std::isfinite(jumps[j])) return invalid();
            baseline[j + 1] = baseline[j] + jumps[j];
        }

        std::vector<double> x_gamma(nm, 0), x_beta(nm, 0), log_prior(nm), log_joint(nm);
        std::vector<double> tilt(nx), x_survival(nx), x_response(nx), x_tilt(nx);
        std::vector<Outcome> components(nm);
        for (int k = 0; k < nx; ++k) {
            for (int j = 0; j < nm; ++j) {
                x_gamma[j] += support(j, k) * par[1 + k];
                x_beta[j] += support(j, k) * par[beta_at + 1 + k];
            }
        }

        NumericVector score(size);
        double log_likelihood = 0;
        int missing_column = 0;
        for (int i = 0; i < n; ++i) {
            if ((i & 127) == 0) Rcpp::checkUserInterrupt();
            const int observed_point = observed[i] - 1;
            const bool missing = observed_point < 0;
            const bool failure = event[i] != 0;
            const int end = risk_end[i];
            double eta = y[i] * par[0], predictor = par[beta_at];
            for (int k = 0; k < nc; ++k) {
                eta += cheap(i, k) * par[1 + nx + k];
                predictor += cheap(i, k) * par[beta_at + 1 + nx + k];
            }

            double normalizer = 0;
            if (drm) {
                std::fill(tilt.begin(), tilt.end(), 0);
                for (int k = 0; k < nx; ++k)
                    for (int w = 0; w < nw; ++w)
                        tilt[k] += cheap(i, w) * par[tilt_at + k * nw + w];

                for (int j = 0; j < nm; ++j)
                    log_prior[j] = j < nm - 1 ? par[mass_at + j] : 0;
                for (int k = 0; k < nx; ++k)
                    for (int j = 0; j < nm; ++j)
                        log_prior[j] += support(j, k) * tilt[k];
                normalizer = log_sum_exp(log_prior);
                if (!std::isfinite(normalizer)) return invalid();
            }

            std::fill(x_survival.begin(), x_survival.end(), 0);
            std::fill(x_response.begin(), x_response.end(), 0);
            std::fill(x_tilt.begin(), x_tilt.end(), 0);
            double survival_score = 0, response_score = 0, variance_score = 0, average_risk = 0;
            double integrated = 0;
            if (missing) {
                for (int j = 0; j < nm; ++j) {
                    log_joint[j] = drm ? log_prior[j] : pan_weights(j, missing_column);
                    if (log_joint[j] == R_NegInf) continue;
                    components[j] = outcome(family, y[i], eta + x_gamma[j], predictor + x_beta[j],
                                            baseline[end], log_variance, inverse_sd, false);
                    log_joint[j] += components[j].log_likelihood;
                }
                integrated = log_sum_exp(log_joint);
                if (!std::isfinite(integrated)) return invalid();
                log_likelihood += integrated - normalizer;
                for (int j = 0; j < nm; ++j) {
                    const double posterior = std::exp(log_joint[j] - integrated);
                    if (posterior == 0) continue;
                    const Outcome& component = components[j];
                    const double g = posterior * component.survival_score;
                    const double b = posterior * component.response_score;
                    survival_score += g;
                    response_score += b;
                    variance_score += posterior * component.variance_score;
                    if (end > 0 && drm) average_risk += posterior * component.risk;
                    for (int k = 0; k < nx; ++k) {
                        x_survival[k] += g * support(j, k);
                        x_response[k] += b * support(j, k);
                    }
                }
                if (donor_scores != nullptr) {
                    // Perturbing a donor's log weight changes the mixture score
                    // by its posterior mass times the centered component score.
                    NumericMatrix& q = *donor_scores;
                    for (int j = 0; j < q.nrow(); ++j) {
                        const double posterior = std::exp(log_joint[j] - integrated);
                        if (posterior == 0) continue;
                        const Outcome& component = components[j];
                        const double g = posterior * (component.survival_score - survival_score);
                        const double b = posterior * (component.response_score - response_score);
                        q(j, 0) += y[i] * g;
                        q(j, beta_at) += b;
                        if (gaussian)
                            q(j, variance_at) += posterior * (component.variance_score - variance_score);
                        for (int k = 0; k < nx; ++k) {
                            q(j, 1 + k) += posterior *
                                (component.survival_score * support(j, k) - x_survival[k]);
                            q(j, beta_at + 1 + k) += posterior *
                                (component.response_score * support(j, k) - x_response[k]);
                        }
                        for (int k = 0; k < nc; ++k) {
                            q(j, 1 + nx + k) += cheap(i, k) * g;
                            q(j, beta_at + 1 + nx + k) += cheap(i, k) * b;
                        }
                    }
                }
                ++missing_column;
            } else {
                Outcome& component = components[observed_point];
                component = outcome(family, y[i], eta + x_gamma[observed_point],
                                    predictor + x_beta[observed_point], baseline[end],
                                    log_variance, inverse_sd, failure);
                log_likelihood += component.log_likelihood;
                if (drm) log_likelihood += log_prior[observed_point] - normalizer;
                survival_score = component.survival_score;
                response_score = component.response_score;
                variance_score = component.variance_score;
                average_risk = component.risk;
                for (int k = 0; k < nx; ++k) {
                    x_survival[k] = survival_score * support(observed_point, k);
                    x_response[k] = response_score * support(observed_point, k);
                }
                if (failure) {
                    log_likelihood += drm ? par[dimension + end - 1] : std::log(jumps[end - 1]);
                    if (drm) score[dimension + end - 1] += 1;
                }
            }

            if (information != nullptr)
                information->add_record(i, observed_point, end, baseline[end], predictor,
                                        inverse_sd, x_beta, components, log_prior, normalizer,
                                        log_joint, integrated);

            if (drm) {
                // The exposure score is the posterior weighted score minus the
                // score under the tilted exposure law, for either record type.
                for (int j = 0; j < nm; ++j) {
                    const double posterior = missing ? std::exp(log_joint[j] - integrated)
                                                     : (j == observed_point ? 1.0 : 0.0);
                    const double difference = posterior - std::exp(log_prior[j] - normalizer);
                    if (j < nm - 1) score[mass_at + j] += difference;
                    for (int k = 0; k < nx; ++k) x_tilt[k] += difference * support(j, k);
                }
                for (int k = 0; k < nx; ++k)
                    for (int w = 0; w < nw; ++w)
                        score[tilt_at + k * nw + w] += cheap(i, w) * x_tilt[k];
                if (end > 0) risk_ends[end] += average_risk;
            }
            score[0] += y[i] * survival_score;
            score[beta_at] += response_score;
            if (gaussian) score[variance_at] += variance_score;
            for (int k = 0; k < nx; ++k) {
                score[1 + k] += x_survival[k];
                score[beta_at + 1 + k] += x_response[k];
            }
            for (int k = 0; k < nc; ++k) {
                score[1 + nx + k] += cheap(i, k) * survival_score;
                score[beta_at + 1 + nx + k] += cheap(i, k) * response_score;
            }
        }
        if (drm) {
            double risk_total = 0;
            for (int j = nt - 1; j >= 0; --j) {
                risk_total += risk_ends[j + 1];
                score[dimension + j] -= jumps[j] * risk_total;
            }
        }
        if (!std::isfinite(log_likelihood)) return invalid();
        for (double& element : score) {
            if (!std::isfinite(element)) return invalid();
            element = -element;
        }
        return List::create(Rcpp::_["value"] = -log_likelihood, Rcpp::_["gradient"] = score);
    }
};

InformationAccumulator::InformationAccumulator(const Likelihood& likelihood)
    : model(likelihood), gaussian(model.family == ResponseFamily::gaussian),
      time_coordinate(2 * model.dimension + gaussian),
      tilt_start(time_coordinate + model.drm),
      compact_size(tilt_start + model.size - model.tilt_at),
      n_mass(model.tilt_at - model.mass_at),
      matrix(model.size, model.size),
      time_cross(model.drm ? model.size : 0, model.drm ? model.nt + 1 : 0),
      component_scores(compact_size, model.nm),
      time_first(model.nt + 1, 0.0), time_second(model.nt + 1, 0.0),
      weight(model.nm), mean(compact_size), u(model.dimension), d(model.dimension),
      prior_mass(static_cast<std::size_t>(n_mass) * batch_size),
      posterior_mass(static_cast<std::size_t>(n_mass) * batch_size) {
    for (int k = 0; k < model.dimension; ++k) coordinates.push_back(k);
    for (int k = 0; k < model.dimension; ++k) coordinates.push_back(model.beta_at + k);
    if (gaussian) coordinates.push_back(model.variance_at);
    if (model.drm) coordinates.push_back(-1);
    for (int k = model.tilt_at; k < model.size; ++k) coordinates.push_back(k);
}

// A global index of -1 denotes the local cumulative hazard A(T). It is
// constant at zero for observations preceding the first event.
void InformationAccumulator::add(int row, int col, int end, double value) {
    if (row < 0 || col < 0) {
        if (end == 0) return;
        if (row == col) time_second[end] += value;
        else time_cross(std::max(row, col), end) += value;
    } else {
        matrix(std::min(row, col), std::max(row, col)) += value;
    }
}

void InformationAccumulator::set_tilt_score(int i, int j) {
    for (int k = 0; k < model.nx; ++k)
        for (int v = 0; v < model.nw; ++v)
            component_scores(tilt_start + k * model.nw + v, j) =
                model.support(j, k) * model.cheap(i, v);
}

void InformationAccumulator::add_component(
    int i, int j, int end, double cumulative, double predictor, double inverse_sd,
    const Outcome& outcome, double probability, bool retain_score) {
    for (int k = 0; k < model.nx; ++k)
        u[1 + k] = d[1 + k] = model.support(j, k);

    double response_curvature;
    if (gaussian) {
        response_curvature = inverse_sd * inverse_sd;
    } else if (model.family == ResponseFamily::binomial) {
        const double small = std::exp(-std::abs(predictor));
        response_curvature = small / ((1 + small) * (1 + small));
    } else {
        response_curvature = std::exp(predictor);
    }
    const double survival_curvature = cumulative == 0 ? 0 : cumulative * outcome.risk;
    const bool active_time = model.drm && end > 0;

    for (int k = 0; k < model.dimension; ++k) {
        const int beta_k = model.beta_at + k;
        const double survival_weight = probability * survival_curvature * u[k];
        const double response_weight = probability * response_curvature * d[k];
        for (int l = 0; l <= k; ++l) {
            matrix(l, k) += survival_weight * u[l];
            matrix(model.beta_at + l, beta_k) += response_weight * d[l];
        }
        if (active_time) time_cross(k, end) += probability * outcome.risk * u[k];
        if (gaussian)
            matrix(beta_k, model.variance_at) += probability * outcome.response_score * d[k];
        if (retain_score) {
            component_scores(k, j) = outcome.survival_score * u[k];
            component_scores(model.dimension + k, j) = outcome.response_score * d[k];
        }
    }
    if (gaussian) {
        const double residual = (model.y[i] - predictor) * inverse_sd;
        matrix(model.variance_at, model.variance_at) += probability * 0.5 * residual * residual;
        if (retain_score) component_scores(2 * model.dimension, j) = outcome.variance_score;
    }
    if (active_time) time_first[end] += probability * outcome.risk;
    if (retain_score && model.drm) {
        component_scores(time_coordinate, j) = active_time ? -outcome.risk : 0.0;
        set_tilt_score(i, j);
    }
}

void InformationAccumulator::flush_mass(const std::vector<double>& buffer, int& count,
                                        double sign) {
    if (count == 0) return;
    // Send a block of probability vectors to R's matrix-product routine.
    // This uses R's configured BLAS without linking a second BLAS or Fortran runtime.
    NumericMatrix probabilities(n_mass, count);
    std::copy_n(buffer.begin(), probabilities.size(), probabilities.begin());
    const Rcpp::Function tcrossprod = Rcpp::Environment::base_env()["tcrossprod"];
    const NumericMatrix ranks = tcrossprod(probabilities);
    for (int col = 0; col < n_mass; ++col)
        for (int row = 0; row <= col; ++row)
            matrix(model.mass_at + row, model.mass_at + col) += sign * ranks(row, col);
    count = 0;
}

void InformationAccumulator::add_covariance(int end, int first, double sign) {
    std::fill(mean.begin() + first, mean.end(), 0.0);
    for (int j = 0; j < model.nm; ++j) {
        if (weight[j] == 0) continue;
        for (int k = first; k < compact_size; ++k)
            mean[k] += weight[j] * component_scores(k, j);
    }
    for (int j = 0; j < model.nm; ++j) {
        if (weight[j] == 0) continue;
        const double weighted = sign * weight[j];
        for (int k = first; k < compact_size; ++k)
            component_scores(k, j) -= mean[k];
        for (int k = first; k < compact_size; ++k) {
            const double factor = weighted * component_scores(k, j);
            for (int l = first; l <= k; ++l)
                add(coordinates[l], coordinates[k], end, factor * component_scores(l, j));
            if (j < n_mass) add(coordinates[k], model.mass_at + j, end, factor);
        }
        if (j < n_mass) matrix(model.mass_at + j, model.mass_at + j) += weighted;
    }
    if (n_mass > 0) {
        std::vector<double>& buffer = sign > 0 ? prior_mass : posterior_mass;
        int& count = sign > 0 ? prior_count : posterior_count;
        std::copy_n(weight.begin(), n_mass,
                    buffer.begin() + static_cast<std::size_t>(n_mass) * count);
        if (++count == batch_size) flush_mass(buffer, count, -sign);
    }
}

void InformationAccumulator::add_record(
    int i, int observed_point, int end, double cumulative, double predictor,
    double inverse_sd, const std::vector<double>& x_beta, const std::vector<Outcome>& outcomes,
    const std::vector<double>& log_prior, double normalizer,
    const std::vector<double>& log_joint, double integrated) {
    u[0] = model.y[i];
    d[0] = 1.0;
    for (int k = 0; k < model.nc; ++k)
        u[1 + model.nx + k] = d[1 + model.nx + k] = model.cheap(i, k);
    if (observed_point >= 0) {
        add_component(i, observed_point, end, cumulative, predictor + x_beta[observed_point],
                      inverse_sd, outcomes[observed_point], 1.0, false);
    } else {
        for (int j = 0; j < model.nm; ++j) {
            weight[j] = std::exp(log_joint[j] - integrated);
            if (weight[j] == 0) continue;
            add_component(i, j, end, cumulative, predictor + x_beta[j], inverse_sd,
                          outcomes[j], weight[j], true);
        }
        // The posterior covariance is subtracted in the negative log Hessian.
        add_covariance(end, 0, -1.0);
    }
    if (model.drm) {
        for (int j = 0; j < model.nm; ++j) {
            weight[j] = std::exp(log_prior[j] - normalizer);
            set_tilt_score(i, j);
        }
        add_covariance(end, tilt_start, 1.0);
    }
}

NumericMatrix InformationAccumulator::finish(NumericVector theta) {
    flush_mass(prior_mass, prior_count, -1.0);
    flush_mass(posterior_mass, posterior_count, 1.0);
    if (model.drm) {
        std::vector<double> jumps(model.nt);
        for (int k = 0; k < model.nt; ++k) jumps[k] = std::exp(theta[model.dimension + k]);
        std::vector<double> cross(model.size, 0.0);
        double first = 0.0, second = 0.0;
        for (int k = model.nt - 1; k >= 0; --k) {
            const int jump = model.dimension + k;
            first += time_first[k + 1];
            second += time_second[k + 1];
            for (int j = 0; j < model.size; ++j) {
                cross[j] += time_cross(j, k + 1);
                if (j < model.dimension || j >= model.beta_at)
                    add(j, jump, 0, jumps[k] * cross[j]);
            }
            for (int l = 0; l <= k; ++l)
                matrix(model.dimension + l, jump) += jumps[l] * jumps[k] * second;
            matrix(jump, jump) += jumps[k] * first;
        }
    }
    for (int col = 0; col < model.size; ++col)
        for (int row = 0; row < col; ++row)
            matrix(col, row) = matrix(row, col);
    for (double value : matrix)
        if (!std::isfinite(value)) Rcpp::stop("Non-finite analytic observed information.");
    return matrix;
}


} // namespace

// [[Rcpp::export]]
SEXP likelihood_create(NumericVector y, IntegerVector event, IntegerVector observed,
                       IntegerVector risk_end, NumericMatrix cheap, NumericMatrix support,
                       int nw, int nt, NumericMatrix pan_weights, NumericVector pan_jumps,
                       std::string family = "gaussian") {
    return Rcpp::XPtr<Likelihood>(
        new Likelihood(y, event, observed, risk_end, cheap, support, nw, nt,
                       pan_weights, pan_jumps, response_family(family)),
        true);
}

// [[Rcpp::export]]
List likelihood_evaluate(SEXP pointer, NumericVector theta) {
    return Rcpp::XPtr<Likelihood>(pointer)->evaluate(theta);
}

// [[Rcpp::export]]
NumericMatrix likelihood_information(SEXP pointer, NumericVector theta) {
    const Rcpp::XPtr<Likelihood> likelihood(pointer);
    InformationAccumulator information(*likelihood);
    const List evaluated = likelihood->evaluate(theta, nullptr, &information);
    if (!std::isfinite(Rcpp::as<double>(evaluated["value"])))
        Rcpp::stop("Cannot evaluate the analytic observed information at this fit.");
    return information.finish(theta);
}

// [[Rcpp::export]]
NumericMatrix pan_donor_scores(SEXP pointer, NumericVector theta, int donor_count) {
    const Rcpp::XPtr<Likelihood> likelihood(pointer);
    if (likelihood->drm || donor_count < 1 || donor_count > likelihood->nm)
        Rcpp::stop("Invalid Pan donor count or likelihood.");
    // The Pan support is ordered with the subcohort donors first.
    NumericMatrix scores(donor_count, likelihood->size);
    const List evaluated = likelihood->evaluate(theta, &scores);
    if (!std::isfinite(Rcpp::as<double>(evaluated["value"])))
        Rcpp::stop("Cannot evaluate the Pan donor scores at this fit.");
    for (double value : scores)
        if (!std::isfinite(value)) Rcpp::stop("Non-finite Pan donor score.");
    return scores;
}
