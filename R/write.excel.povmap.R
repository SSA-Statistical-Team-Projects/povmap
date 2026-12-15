#' Exports a povmapObject to an Excel File or OpenDocument Spreadsheet
#'
#' Function \code{write.excel} enables the user to export point and MSE
#' estimates as well as diagnostics from the \code{summary} to an Excel file.
#' The user can choose if the results should be reported in one or several Excel
#' sheets. Furthermore, a selection of indicators can be specified.
#' Respectively the function \code{write.ods} enables the export to OpenDocument
#' Spreadsheets. Note that while \code{write.exel} will create a single document
#' \code{write.ods} will create a group of files.
#' @param object an object of type "povmap", representing point and
#' MSE estimates.
#' @param file path and filename of the spreadsheet to create. It should end on
#' .xlsx or .ods respectively.
#' @param indicator optional character vector that selects which indicators
#' shall be returned: (i) all calculated indicators ("all");
#' (ii) each indicator name: "Mean", "Quantile_10", "Quantile_25", "Median",
#' "Quantile_75", "Quantile_90", "Head_Count",
#' "Poverty_Gap", "Gini", "Quintile_Share" or the function name/s of
#' "custom_indicator/s"; (iii) groups of indicators: "Quantiles", "Poverty" or
#' "Inequality". Note, additional custom indicators can be
#' defined as argument for model-based approaches (see also \code{\link{ebp}})
#' and do not appear in groups of indicators even though these might belong to
#' one of the groups. If the \code{model} argument is of type "fh",
#' indicator can be set to "all", "Direct", FH", or "FH_Bench" (if povmap
#' object is overwritten by function benchmark). Defaults to "all".
#' @param MSE logical. If \code{TRUE}, the MSE or Variance of the povmapObject is exported.
#' Defaults to \code{FALSE}.
#' @param CV logical. If \code{TRUE}, the CV of the povmapObject is exported.
#' Defaults to \code{FALSE}.
#' @param split logical. If \code{TRUE}, point estimates, MSE and CV are written
#' to different sheets in the Excel file. In \code{write.ods} \code{TRUE} will
#' result in different files for point estimates and their precisions.
#' Defaults to \code{FALSE}.
#' @param model logical if \code{FALSE}, the estimation model is not exported
#'Defaults to \code{TRUE}.
#' @param gammas logical if \code{TRUE}, estimated gamma parameters are output
#' in a separate worksheet. Defaults to \code{FALSE}.
#' @param domain_names vector specifies optional vector of domain names to output
#' with estimates. Defaults to \code{NULL}
#'
#' @return An Excel file is created in your working directory, or at the given
#' path. Alternatively multiple ODS files are created at the given path.
#' @details These functions create an Excel file via the package
#' \pkg{openxlsx} and ODS files via the package
#' \pkg{readODS}.
#' Both packages require a zip application to be available to \R. If this is not
#' the case the authors of \pkg{openxlsx} suggest the first of the
#' following two ways.
#' \itemize{
#' \item Install Rtools from: http://cran.r-project.org/bin/windows/Rtools/ and
#' modify the system PATH during installation.
#' \item If Rtools is installed, but no system path variable is set. One can
#' set such a variable temporarily to \R by a command like:
#' \code{Sys.setenv("R_ZIPCMD" = "PathToTheRToolsFolder/bin/zip.exe")}.
#' }
#' To check if a zip application is available they recommend the command
#' \code{shell("zip")}.
#' @seealso \code{\link{direct}}, \code{\link{povmapObject}}, \code{\link{ebp}},
#' \code{\link{fh}}
#' @examples
#'
#' \donttest{
#' # Loading data - population and sample data
#' data("eusilcA_pop")
#' data("eusilcA_smp")
#'
#' # Generate povmap object with two additional indicators; here via function
#' # ebp()
#' povmap_model <- ebp(
#'   fixed = eqIncome ~ gender + eqsize + cash +
#'     self_empl + unempl_ben + age_ben + surv_ben + sick_ben + dis_ben + rent +
#'     fam_allow + house_allow + cap_inv + tax_adj, pop_data = eusilcA_pop,
#'   pop_domains = "district", smp_data = eusilcA_smp, smp_domains = "district",
#'   threshold = function(y) {
#'     0.6 * median(y)
#'   }, L = 50, MSE = TRUE, B = 50,
#'   custom_indicator = list(
#'     my_max = function(y) {
#'       max(y)
#'     },
#'     my_min = function(y) {
#'       min(y)
#'     }
#'   ), na.rm = TRUE, cpus = 1
#' )
#'
#' # Example 1: Export estimates for all indicators and uncertainty measures
#' # and diagnostics to Excel
#' write.excel(povmap_model, indicator = "all",  MSE = TRUE, CV = TRUE)
#'
#' # Example 2: Single Excel sheets for point, MSE and CV estimates
#' write.excel(povmap_model, indicator = "all", MSE = TRUE, CV = TRUE,
#'             split = TRUE)
#'
#' # Example 3: Same as example 1 but for an ODS output, skipped due to lack of zip app
#' # write.ods(povmap_model, indicator = "all", MSE = TRUE, CV = TRUE)
#' }
#'
#' @export
#' @importFrom openxlsx createWorkbook createStyle freezePane
#' @importFrom openxlsx addWorksheet writeData saveWorkbook
#' @importFrom openxlsx addStyle writeDataTable setColWidths
#'
write.excel <- function(object,
                        file = NULL,
                        indicator = "all",
                        MSE = FALSE,
                        CV = FALSE,
                        split = FALSE,
                        model = TRUE,
                        gammas = FALSE,
                        domain_names = NULL) {


  if (is.null(file) == TRUE) {
    file <- file.path(tempdir(), "excel_output.xlsx")
  }

  writeexcel_check(
    object = object,
    file = file,
    split = split
  )

  wb <- createWorkbook()

  headlines_cs <- createStyle(
    fontColour = "#ffffff",
    halign = "center",
    valign = "center",
    fgFill = NULL,
    textDecoration = "Bold",
    border = "Bottom",
    borderStyle = "medium"
  )

  if (inherits(object, "direct")) {
    wb <- add_summary_direct(
      object = object,
      wb = wb,
      headlines_cs = headlines_cs
    )
  } else if (inherits(object, "ebp")) {
    wb <- add_summary_ebp(
      object = object, wb = wb,
      headlines_cs = headlines_cs
    )
  } else if (inherits(object, "fh")) {
    wb <- add_summary_fh(
      object = object, wb = wb,
      headlines_cs = headlines_cs
    )
  }
    else if (inherits(object, "ell")) {
      wb <- add_summary_ell(
        object = object, wb = wb,
        headlines_cs = headlines_cs
      )
  } else if(inherits(object, "hdp")){
    wb <- add_summary_hdp(
      object = object, wb = wb,
      headlines_cs = headlines_cs
    )
  } else if (inherits(object, "megb")) {
    wb <- add_summary_megb(
      object = object, wb = wb,
      headlines_cs = headlines_cs
    )
  } else if (inherits(object,"xgb")) {
    wb <- add_summary_xgb(
      object = object, wb = wb,
      headlines_cs = headlines_cs
    )
  }

  if (!split && (MSE || CV)) {
    wb <- add_estims(
      object = object,
      indicator = indicator,
      wb = wb,
      headlines_cs = headlines_cs,
      MSE = MSE,
      CV = CV,
      domain_names = domain_names
    )
  } else {
    wb <- add_pointests(
      wb = wb,
      object = object,
      indicator = indicator,
      headlines_cs = headlines_cs,
      domain_names = domain_names
    )
    if (MSE || CV) {
      wb <- add_precisions(
        object = object,
        indicator = indicator,
        MSE = MSE,
        wb = wb,
        headlines_cs = headlines_cs,
        CV = CV
      )
    }
  }

  if (model) {
    if (inherits(object, "megb")) {
      wb <- add_model_megb(object = object, wb = wb)
    } else if (inherits(object,"xgb")) {
      wb <- add_model_xgb(object=object,wb=wb)
    } else {
      wb <- add_model(object=object, wb=wb)
    }
  }

  if (gammas) {
    wb <- add_gammas(object=object,
                     wb=wb)
  }


  saveWorkbook(wb, file, overwrite = TRUE)

}

add_summary_ebp <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(
    su$out_of_smp,
    su$in_smp, su$size_pop,
    su$size_smp
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains",
    "out of sample observations",
    "in sample observations"
  )
  df_size_dom <- as.data.frame(su$size_dom)

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary",
    x = "Empirical Best Prediction", colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_nobs)

  writeDataTable(
    x = df_size_dom,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_size_dom)


  if (!is.null(su$transform)) {
    writeDataTable(
      x = su$transform,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )

    starting_row <- starting_row + 2 + nrow(su$transform)
  }


  writeDataTable(
    x = su$normality,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )
  starting_row <- starting_row + 2 + nrow(su$normality)

  writeDataTable(
    x = su$variance,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(su$variance)


  writeDataTable(
    x = su$coeff_determ,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 4,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(su$coeff_determ)
  writeDataTable(
    x = su$shrinkage,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )




  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}

add_summary_ell <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(
    su$out_of_smp,
    su$in_smp, su$size_pop,
    su$size_smp
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains",
    "out of sample observations",
    "in sample observations"
  )
  df_size_dom <- as.data.frame(su$size_dom)

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary",
    x = "ELL", colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_nobs)

  writeDataTable(
    x = df_size_dom,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_size_dom)


  if (!is.null(su$transform)) {
    writeDataTable(
      x = su$transform,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )

    starting_row <- starting_row + 2 + nrow(su$transform)
  }


  writeDataTable(
    x = su$normality,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(su$normality)

  writeDataTable(
    x = su$variance,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(su$variance)



  writeDataTable(
    x = su$coeff_determ,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 4,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}



add_summary_hdp <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(
    su$out_of_smp,
    su$in_smp, su$size_pop,
    su$size_smp
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains",
    "out of sample observations",
    "in sample observations"
  )
  df_size_dom <- as.data.frame(su$size_dom)

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary",
    x = "Empirical Best Prediction", colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_nobs)

  writeDataTable(
    x = df_size_dom,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_size_dom)


  if (!is.null(su$transform)) {
    writeDataTable(
      x = su$transform,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )

    starting_row <- starting_row + 2 + nrow(su$transform)
  }

  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}

add_summary_xgb <- function(object, wb, headlines_cs,
                            title = "Extreme Gradient Boosting") {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(
    su$dom_info$"Out-of-sample",
    su$dom_info$"In-sample",
    su$pop_size,
    su$smp_size
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains",
    "out of sample observations",
    "in sample observations"
  )
  df_size_dom <- as.data.frame(su$sizedom_smp_pop)

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary",
    x = title, colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  df_nobs <- cbind(rownames(df_nobs),df_nobs)
  colnames(df_nobs)[1] <- " "
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = F,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )



  starting_row <- starting_row + 2 + nrow(df_nobs)
  df_size_dom <- cbind(rownames(df_size_dom),df_size_dom)
  colnames(df_size_dom)[1] <- " "
  writeDataTable(
    x = df_size_dom,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_size_dom)


  if (!is.null(su$transform)) {
    writeDataTable(
      x = su$transform,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )

    starting_row <- starting_row + 2 + nrow(su$transform)
  }

  writeDataTable(
    x = su$coeff_determ,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 4,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(su$coeff_determ)

  writeDataTable(
    x = su$var_decomp,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 4,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}





add_summary_megb <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary",
    x = "Mixed Effects Gradient Boosting", colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  # Domain counts
  df_nobs <- data.frame(Count = c(
    su$dom_info$"Out-of-sample",
    su$dom_info$"In-sample",
    su$pop_size,
    su$smp_size
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains",
    "population observations",
    "sample observations"
  )
  df_nobs <- cbind(" " = rownames(df_nobs), df_nobs)

  starting_row <- 5
  writeDataTable(
    x = df_nobs, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 3,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  # Domain size distribution
  df_size_dom <- as.data.frame(su$sizedom_smp_pop)
  df_size_dom <- cbind(" " = rownames(df_size_dom), df_size_dom)

  starting_row <- starting_row + 2 + nrow(df_nobs)
  writeDataTable(
    x = df_size_dom, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 3,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  # Goodness-of-fit
  starting_row <- starting_row + 2 + nrow(df_size_dom)
  writeDataTable(
    x = su$coeff_determ, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 4,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  # Variance decomposition
  starting_row <- starting_row + 2 + nrow(su$coeff_determ)
  writeDataTable(
    x = su$var_decomp, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 4,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  # Shrinkage factors (gamma_i distribution)
  starting_row <- starting_row + 2 + nrow(su$var_decomp)
  df_shrink <- data.frame(t(as.matrix(su$shrinkage)), check.names = FALSE)
  writeDataTable(
    x = df_shrink, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 4,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  # Model info (transformation, engine, variance components)
  starting_row <- starting_row + 2 + nrow(df_shrink)
  df_megb <- data.frame(
    " " = rownames(su$megb_info),
    Value = su$megb_info[[1]],
    check.names = FALSE, stringsAsFactors = FALSE
  )
  writeDataTable(
    x = df_megb, withFilter = FALSE, wb = wb, sheet = "summary",
    startRow = starting_row, startCol = 3,
    rowNames = FALSE, headerStyle = headlines_cs,
    colNames = TRUE, tableStyle = "TableStyleMedium2"
  )

  setColWidths(wb = wb, sheet = "summary", cols = 3:12, widths = "auto")
  return(wb)
}

add_summary_fh <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(
    su$out_of_smp,
    su$in_smp
  ))
  rownames(df_nobs) <- c(
    "out of sample domains",
    "in sample domains"
  )

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary", x = "Fay-Herriot Approach",
    colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_nobs)

  if (su$model$correlation == "no") {
    estimMethods <- data.frame(su$method$method, su$model$variance,
                               su$method$MSE_method,
                               row.names = ""
    )
    names(estimMethods) <- c(
      "Variance estimation", "Estimated variance",
      "MSE estimation"
    )
    if (su$method$method == "reblup") {
      estimMethods$k <- su$model$k
      estimMethods <- estimMethods[, c(
        "Variance estimation",
        "Estimated variance",
        "k", "MSE estimation"
      )]
    } else if (su$method$method == "reblupbc") {
      estimMethods$k <- su$model$k
      estimMethods$mult_constant <- su$model$mult_constant
      estimMethods <- estimMethods[, c(
        "Variance estimation",
        "Estimated variance",
        "k", "mult_constant",
        "MSE estimation"
      )]
    }
  } else if (su$model$correlation == "spatial") {
    estimMethods <- data.frame(su$method$method, su$model$variance["variance"],
                               su$model$variance["correlation"],
                               su$method$MSE_method,
                               row.names = ""
    )
    names(estimMethods) <- c(
      "Variance estimation", "Estimated variance",
      "Spatial correlation", "MSE estimation"
    )
    if (su$method$method == "reblup") {
      estimMethods$k <- su$model$k
      estimMethods <- estimMethods[, c(
        "Variance estimation",
        "Estimated variance",
        "k", "Spatial correlation",
        "MSE estimation"
      )]
    } else if (su$method$method == "reblupbc") {
      estimMethods$k <- su$model$k
      estimMethods$mult_constant <- su$model$mult_constant
      estimMethods <- estimMethods[, c(
        "Variance estimation",
        "Estimated variance",
        "k", "mult_constant",
        "Spatial correlation",
        "MSE estimation"
      )]
    }
  }


  writeDataTable(
    x = estimMethods,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(estimMethods)


  if (!is.null(su$transform)) {
    writeDataTable(
      x = su$transform,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )

    starting_row <- starting_row + 2 + nrow(su$transform)
  }


  writeDataTable(
    x = su$normality,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )
  starting_row <- starting_row + 2 + nrow(su$normality)

  if (su$model$correlation == "no" && !(su$method$method %in%
                                        c("reblup", "reblupbc") |
                                        su$method$method == "me")) {
    writeDataTable(
      x = su$model$model_select,
      wb = wb,
      withFilter = FALSE,
      sheet = "summary",
      startRow = starting_row,
      startCol = 3,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      colNames = TRUE,
      tableStyle = "TableStyleMedium2"
    )
  }


  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}

add_summary_direct <- function(object, wb, headlines_cs) {
  su <- summary(object)

  title_cs <- createStyle(
    fontSize = 14,
    border = "Bottom",
    halign = "left",
    borderStyle = "thick",
    textDecoration = "bold"
  )

  df_nobs <- data.frame(Count = c(su$in_smp, su$size_smp))
  rownames(df_nobs) <- c(
    "in sample domains",
    "in sample observations"
  )
  df_size_dom <- as.data.frame(su$size_dom)

  addWorksheet(wb, sheetName = "summary", gridLines = FALSE)

  writeData(
    wb = wb, sheet = "summary", x = "Direct Estimation",
    colNames = FALSE
  )
  addStyle(
    wb = wb, sheet = "summary", cols = 1, rows = 1,
    style = title_cs, stack = TRUE
  )

  starting_row <- 5
  writeDataTable(
    x = df_nobs,
    withFilter = FALSE,
    wb = wb,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_nobs)

  writeDataTable(
    x = df_size_dom,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = TRUE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  starting_row <- starting_row + 2 + nrow(df_size_dom)

  df_smp_sizes <- as.data.frame(su$smp_size_tab)
  colnames(df_smp_sizes) <- c("Domain", "Frequency")
  writeDataTable(
    x = df_smp_sizes,
    wb = wb,
    withFilter = FALSE,
    sheet = "summary",
    startRow = starting_row,
    startCol = 3,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    colNames = TRUE,
    tableStyle = "TableStyleMedium2"
  )

  setColWidths(
    wb = wb,
    sheet = "summary",
    cols = 3:9,
    widths = "auto"
  )
  return(wb)
}


add_pointests <- function(object, indicator, wb, headlines_cs,domain_names=domain_names) {
  addWorksheet(wb, sheetName = "Point Estimators", gridLines = FALSE)

  if (is.null(indicator) || !all(indicator == "all" |
                                 indicator == "Quantiles" |
                                 indicator == "quantiles" |
                                 indicator == "Poverty" |
                                 indicator == "poverty" |
                                 indicator == "Inequality" |
                                 indicator == "inequality" |
                                 indicator == "Custom" |
                                 indicator == "custom" |
                                 indicator %in% names(object$ind[-1]))) {
    stop(strwrap(prefix = " ", initial = "",
                 paste0("The argument indicator is set to ", indicator, ". The
                        argument only allows to be set to all, a name of
                        estimated indicators or indicator groups as described
                        in help(estimators.povmap).")))
  }

  data <- point_povmap(object = object, indicator = indicator)$ind

  if (!is.null(domain_names)) {
    data <- data.frame(domain_names,data)
  }

  writeDataTable(
    x = data,
    sheet = "Point Estimators",
    wb = wb,
    startRow = 1,
    startCol = 1,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    tableStyle = "TableStyleMedium2",
    withFilter = FALSE
  )

  setColWidths(
    wb = wb,
    sheet = "Point Estimators",
    cols = seq_len(ncol(data)),
    widths = "auto"
  )

  freezePane(
    wb = wb,
    sheet = "Point Estimators",
    firstRow = TRUE,
    firstCol = TRUE
  )
  return(wb)
}

add_precisions <- function(object, indicator, MSE, wb, headlines_cs, CV) {
  if (inherits(object, "xgb") || inherits(object, "ell"))
    object$MSE <- object$var
  precisions <- mse_emdi(object = object, indicator = indicator, CV = TRUE)

  var_sheet <- if (inherits(object, "xgb") || inherits(object, "ell"))
    "Variance Estimators" else "MSE Estimators"

  if (MSE) {
    addWorksheet(wb, sheetName = var_sheet, gridLines = FALSE)

    writeDataTable(
      x = precisions$ind,
      sheet = var_sheet,
      wb = wb,
      startRow = 1,
      startCol = 1,
      rowNames = FALSE,
      headerStyle = headlines_cs,
      tableStyle = "TableStyleMedium2",
      withFilter = FALSE
    )
    setColWidths(
      wb = wb,
      sheet = var_sheet,
      cols = seq_len(ncol(precisions$ind)),
      widths = "auto"
    )
    freezePane(
      wb = wb,
      sheet = var_sheet,
      firstRow = TRUE,
      firstCol = TRUE
    )
  }
  if (CV) {
    addWorksheet(wb, sheetName = "CV Estimators", gridLines = FALSE)

    writeDataTable(precisions$ind_cv,
                   wb          = wb,
                   sheet       = "CV Estimators",
                   startRow    = 1,
                   startCol    = 1,
                   rowNames    = FALSE,
                   headerStyle = headlines_cs,
                   tableStyle  = "TableStyleMedium2",
                   withFilter  = FALSE
    )

    setColWidths(
      wb = wb,
      sheet = "CV Estimators",
      cols = seq_len(ncol(precisions$ind_cv)),
      widths = "auto"
    )

    freezePane(
      wb = wb,
      sheet = "CV Estimators",
      firstRow = TRUE,
      firstCol = TRUE
    )
  }
  return(wb)
}

add_estims <- function(object, indicator, wb, headlines_cs, MSE, CV,domain_names) {
  addWorksheet(wb, sheetName = "Estimates", gridLines = FALSE)
  data <- estimators(
    object = object, indicator = indicator,
    MSE = MSE, CV = CV
  )$ind

  if (inherits(object, "xgb")) {
    # Append CI bounds (Lower, Upper, and benchmarked equivalents if present)
    if (!is.null(object$CI)) {
      data <- merge(data, object$CI, by = "Domain", all.x = TRUE)
    }
    # Append population weight sums per domain
    fwk <- object$framework
    pop_source <- if (!is.null(fwk$X_pop)) fwk$X_pop else fwk$pop_data
    if (!is.null(fwk$pop_weights) && !is.null(pop_source)) {
      pop_sums <- tapply(pop_source[[fwk$pop_weights]],
                         pop_source[[fwk$domains]], sum)
      pop_df <- data.frame(Domain     = names(pop_sums),
                           Population = as.numeric(pop_sums),
                           stringsAsFactors = FALSE)
      data <- merge(data, pop_df, by = "Domain", all.x = TRUE)
    }
  }

  if (!is.null(domain_names)) {
    data <- data.frame(domain_names,data)
  }

  writeDataTable(
    x = data,
    sheet = "Estimates",
    wb = wb,
    startRow = 1,
    startCol = 1,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    tableStyle = "TableStyleMedium2",
    withFilter = FALSE
  )

  setColWidths(
    wb = wb,
    sheet = "Estimates",
    cols = seq_len(ncol(data)),
    widths = "auto"
  )

  freezePane(
    wb = wb,
    sheet = "Estimates",
    firstRow = TRUE,
    firstCol = TRUE
  )
  return(wb)
}

# write model coefficients to model worksheet
add_model <- function(object,  wb) {

  model <- ebp_reportcoef_table(object,decimals=3)
  addWorksheet(wb, sheetName = "Model", gridLines = FALSE)
  headlines_cs <- createStyle(
    fontColour = "#ffffff",
    halign = "center",
    valign = "center",
    fgFill = NULL,
    textDecoration = "Bold",
    border = "Bottom",
    borderStyle = "medium"
  )

  writeDataTable(
    x = model,
    sheet = "Model",
    wb = wb,
    startRow = 1,
    startCol = 1,
    rowNames = FALSE,
    headerStyle = headlines_cs,
    tableStyle = "TableStyleMedium2",
    withFilter = FALSE
  )
  return(wb)
}

#Write feature names and shapley score values to model worksheet
add_model_xgb <- function(object,  wb) {

Xvars <-  .xgb_feature_names(object$model)
Yvar <- object$framework$outcome
smp_data <- as.matrix(object$framework$smp_data[,Xvars])
abs_shap_values <- as.data.frame(abs(predict(object$model, smp_data, predcontrib = T)))
abs_shap_values <- abs_shap_values[,-ncol(abs_shap_values)]
weights <- object$framework$smp_weights_vec

weighted_mean_shap_values <- as.matrix(apply(abs_shap_values, 2, function(x) weighted.mean(x, w = weights)))
weighted_mean_shap_values <- weighted_mean_shap_values[order(weighted_mean_shap_values[,1],decreasing=T),]
weighted_mean_shap_values <- data.frame(Variable = names(weighted_mean_shap_values),Shapley_score = weighted_mean_shap_values/sum(weighted_mean_shap_values))

addWorksheet(wb, sheetName = "Model", gridLines = FALSE)
headlines_cs <- createStyle(
  fontColour = "#ffffff",
  halign = "center",
  valign = "center",
  fgFill = NULL,
  textDecoration = "Bold",
  border = "Bottom",
  borderStyle = "medium"
)

writeDataTable(
  x = weighted_mean_shap_values,
  sheet = "Model",
  wb = wb,
  startRow = 1,
  startCol = 1,
  rowNames = FALSE,
  headerStyle = headlines_cs,
  tableStyle = "TableStyleMedium2",
  withFilter = FALSE
)
return(wb)
}


# Write xgb.importance table for a MEGB model (no SHAP; engine-agnostic)
add_model_megb <- function(object, wb) {

  headlines_cs <- createStyle(
    fontColour     = "#ffffff",
    halign         = "center",
    valign         = "center",
    fgFill         = NULL,
    textDecoration = "Bold",
    border         = "Bottom",
    borderStyle    = "medium"
  )

  addWorksheet(wb, sheetName = "Model", gridLines = FALSE)

  if (object$gbm_engine %in% c("xgboost", "lightgbm") && !is.null(object$model)) {
    imp <- tryCatch(
      as.data.frame(get_feature_importance(engine = object$gbm_engine, model = object$model)),
      error = function(e) NULL
    )
    if (!is.null(imp) && nrow(imp) > 0) {
      imp_df <- data.frame(
        Feature   = imp$Feature,
        Gain      = imp$Gain,
        Cover     = imp$Cover,
        Frequency = imp$Frequency
      )
    } else {
      imp_df <- data.frame(Note = "Feature importance not available")
    }
  } else {
    imp_df <- data.frame(
      Note = paste("Feature importance display not yet supported for",
                   object$gbm_engine, "engine")
    )
  }

  writeDataTable(
    x           = imp_df,
    sheet       = "Model",
    wb          = wb,
    startRow    = 1,
    startCol    = 1,
    rowNames    = FALSE,
    headerStyle = headlines_cs,
    tableStyle  = "TableStyleMedium2",
    withFilter  = FALSE
  )
  return(wb)
}







add_gammas <- function(object,  wb) {
   gammas <- data.frame("Domain" = unique(object$framework$smp_domains_vec),"Gamma" = object$model_par$gamma)
   addWorksheet(wb, sheetName = "Gammas", gridLines = FALSE)
   headlines_cs <- createStyle(
     fontColour = "#ffffff",
     halign = "center",
     valign = "center",
     fgFill = NULL,
     textDecoration = "Bold",
     border = "Bottom",
     borderStyle = "medium"
   )
   writeDataTable(
     x = gammas,
     sheet = "Gammas",
     wb = wb,
     startRow = 1,
     startCol = 1,
     rowNames = FALSE,
     headerStyle = headlines_cs,
     tableStyle = "TableStyleMedium2",
     withFilter = FALSE
   )
  return(wb)
}





