#' get_ST_prob_term()
#'
#' Helper function that generates Stan code to compute P(e via ST) for %ST calculation
#'
#' @param transmission_func String (e.g. "standard", "freqdep_f", "freqdep_k")
#' @param separate_s Boolean: Is s estimated separately per network?
#' @param veff_params Character vector: Which params vary by ID
#' @param veff_idx string of how to index veffs
#' @param num_networks Integer: Number of networks
#' @param s_var String to use for s variable: e.g. "s_prime"
#' @param id_var String for id indexes: e.g., "id"
#' @param trial_var String for trial indexes: e.g., "trial"
#' @param time_var String: e.g., "time_step"
#' @param net_var String: e.g., "A"
#' @param ILVs_variable_effects String containing ILV effects on s
#' @param ILVm_variable_effects String containing multiplicative ILV effects
#' @param weibull_term String containing gamma etc
#' @param high_res boolean indicating if high_res
#' @return String of Stan code for GQ block to accumulate psoc and psocn
get_ST_prob_term <- function(transmission_func,
                             separate_s = FALSE, veff_params = c(), veff_idx = "id",
                             num_networks = 1,
                             s_var = "s_prime",
                             id_var = "id", trial_var = "trial", time_var = "time_step",
                             net_var = "A",
                             ILVs_variable_effects = "",
                             ILVm_variable_effects = "",
                             weibull_term = "",
                             high_res = F) {
    # choose s term
    s_term <- if (num_networks > 1 && separate_s) {
        if ("s" %in% veff_params) glue::glue("{s_var}[network, {veff_idx}]") else glue::glue("{s_var}[network]")
    } else {
        if ("s" %in% veff_params) glue::glue("{s_var}[{veff_idx}]") else glue::glue("{s_var}")
    }

    if (nchar(weibull_term)) {
        full_s_term <- glue::glue("{ILVm_variable_effects} {s_term} {ILVs_variable_effects} * {weibull_term}")
    } else {
        full_s_term <- glue::glue("{ILVm_variable_effects} {s_term} * D[{trial_var}, {time_var}] {ILVs_variable_effects}")
    }


    net_expr <- glue::glue("{net_var}[network, {trial_var}, {time_var}][{id_var}, ]")

    active_expr <- glue::glue("dot_product({net_expr}, Z[{trial_var}][{time_var}, ])")
    inactive_expr <- glue::glue("dot_product({net_expr}, (Pres[{trial_var}][{time_var}, ] - Zn[{trial_var}][{time_var}, ]))")

    st_lines <- switch(transmission_func,
        "standard" = glue::glue("
    for (network in 1:N_networks) {{
        real Tn = {active_expr};
        psocn_sum[network] += ({full_s_term} * Tn) / lambda;
    }}
    count_ST += 1;
    "),
        "freqdep_f" = {
            f_term <- if ("f" %in% veff_params & !separate_s) {
                glue::glue("f[{veff_idx}]")
            } else if ("f" %in% veff_params & separate_s) {
                glue::glue("f[network,{veff_idx}]")
            } else if (!is.element("f", veff_params) & separate_s) {
                glue::glue("f[network]")
            } else {
                "f"
            }
            glue::glue("
      for (network in 1:N_networks) {{
          real active = {active_expr};
          real inactive = {inactive_expr};
          real frac = pow(active, {f_term}) / (pow(active, {f_term}) + pow(inactive, {f_term}));
          psocn_sum[network] += ({full_s_term} * frac) / lambda;
      }}
      count_ST += 1;
      ")
        },
        "freqdep_k" = {
            k_term <- if ("k" %in% veff_params & !separate_s) {
                glue::glue("k_shape[{veff_idx}]")
            } else if ("k" %in% veff_params & separate_s) {
                glue::glue("k_shape[network,{veff_idx}]")
            } else if (!is.element("k", veff_params) & separate_s) {
                glue::glue("k_shape[network]")
            } else {
                "k_shape"
            }
            if (!high_res) {
                glue::glue("
      for (network in 1:N_networks) {{
          real numer = {active_expr};
          real denom = numer + dot_product({net_expr}, (Pres[{trial_var}][{time_var}, ] - Zn[{trial_var}][{time_var}, ]));
          real prop = denom > 0 ? numer / denom : 0.0;
          real dini = dini_func(prop, {k_term});
          psocn_sum[network] += ({full_s_term} * dini) / lambda;
      }}
      count_ST += 1;
      ")
            }
        },
        stop("Unsupported transmission_func")
    )

    return(st_lines)
}
