#' Module descriptor for `jaspEsciNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspEsciNg",
  version  = "0.1.0",
  analyses = list(
    jasp_describe                    = jasp_describe,
    jasp_estimate_mdiff_one          = jasp_estimate_mdiff_one,
    jasp_estimate_mdiff_two          = jasp_estimate_mdiff_two,
    jasp_estimate_mdiff_paired       = jasp_estimate_mdiff_paired,
    jasp_estimate_mdiff_ind_contrast = jasp_estimate_mdiff_ind_contrast,
    jasp_estimate_mdiff_2x2          = jasp_estimate_mdiff_2x2,
    jasp_estimate_r                  = jasp_estimate_r,
    jasp_estimate_rdiff_two          = jasp_estimate_rdiff_two,
    jasp_estimate_pdiff_one          = jasp_estimate_pdiff_one,
    jasp_estimate_pdiff_two          = jasp_estimate_pdiff_two,
    jasp_estimate_pdiff_paired       = jasp_estimate_pdiff_paired,
    jasp_meta_mean                   = jasp_meta_mean,
    jasp_meta_mdiff_two              = jasp_meta_mdiff_two,
    jasp_meta_r                      = jasp_meta_r,
    jasp_meta_proportion             = jasp_meta_proportion,
    jasp_meta_pdiff_two              = jasp_meta_pdiff_two
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
