pkgs <- c("shiny", "rhandsontable")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs, dependencies = TRUE)
}
library(shiny)
library(rhandsontable)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

forward_diff_table <- function(y) {
  n <- length(y)
  mat <- matrix(NA_real_, nrow = n, ncol = n)
  mat[, 1] <- y
  if (n >= 2) {
    for (j in 2:n) {
      for (i in 1:(n - j + 1)) mat[i, j] <- mat[i + 1, j - 1] - mat[i, j - 1]
    }
  }
  mat
}

backward_diff_table <- function(y) {
  n <- length(y)
  mat <- matrix(NA_real_, nrow = n, ncol = n)
  mat[, 1] <- y
  if (n >= 2) {
    for (j in 2:n) {
      for (i in j:n) mat[i, j] <- mat[i, j - 1] - mat[i - 1, j - 1]
    }
  }
  mat
}

fmt_num <- function(val, digits = 4) format(round(val, digits), nsmall = digits, trim = TRUE, scientific = FALSE)
fmt_clean <- function(val) sub("\\.?0+$", "", format(round(val, 6), scientific = FALSE, trim = TRUE))

eval_newton <- function(x, y, x_eval, deg, method = c("forward", "backward")) {
  method <- match.arg(method)
  n <- length(x)
  deg <- max(1L, min(as.integer(deg), n - 1L))
  h <- x[2] - x[1]
  
  if (method == "forward") {
    x_ref <- x[1]; y_ref <- y[1]
    u <- (x_eval - x_ref) / h
    tbl <- forward_diff_table(y)
    coeffs <- vapply(1:deg, function(k) tbl[1, k + 1], numeric(1))
  } else {
    x_ref <- x[n]; y_ref <- y[n]
    u <- (x_eval - x_ref) / h
    tbl <- backward_diff_table(y)
    coeffs <- vapply(1:deg, function(k) tbl[n, k + 1], numeric(1))
  }
  
  terms_val <- numeric(deg); prod_u_vec <- numeric(deg); fact_vec <- numeric(deg); u_factors <- character(deg)
  prod_u <- 1; fact_k <- 1; total <- y_ref
  
  for (k in 1:deg) {
    u_curr <- if (method == "forward") (u - (k - 1)) else (u + (k - 1))
    u_factors[k] <- fmt_clean(u_curr)
    prod_u <- prod_u * u_curr
    fact_k <- fact_k * k
    prod_u_vec[k] <- prod_u
    fact_vec[k] <- fact_k
    tk <- (prod_u / fact_k) * coeffs[k]
    terms_val[k] <- tk
    total <- total + tk
  }
  
  list(
    method = method, n_idx = n - 1L, deg = deg, h = h,
    x_ref = x_ref, y_ref = y_ref, u = u, u_factors = u_factors,
    coeffs = coeffs, prod_u = prod_u_vec, facts = fact_vec,
    terms_val = terms_val, value = total, table = tbl
  )
}

reindex_df <- function(df) {
  df$i <- seq_len(nrow(df)) - 1L
  df[, c("i", "xi", "yi"), drop = FALSE]
}

frac_html <- function(num, den) {
  sprintf("<span class='frac'><span class='num'>%s</span><span class='den'>%s</span></span>", num, den)
}

mark_circled_diff <- function(val_str, method = c("forward", "backward"), order_k, idx_label) {
  method <- match.arg(method)
  sym <- if (method == "forward") "&Delta;" else "&nabla;"
  sym_full <- if (order_k == 0L) sprintf("y<sub>%d</sub>", idx_label) else sprintf("%s<sup>%d</sup>y<sub>%d</sub>", sym, order_k, idx_label)
  sprintf("<span class='circled-wrap'><span class='circled-val'>%s</span><span class='diff-sym-tag'>%s</span></span>", val_str, sym_full)
}

build_staggered_general_html <- function(method = c("forward", "backward"), max_ord = 4L) {
  method <- match.arg(method)
  sym <- if (method == "forward") "&Delta;" else "&nabla;"
  n <- max_ord + 1L; total_rows <- 2L * n - 1L
  headers <- paste0("<th>x</th><th>y</th>", paste(vapply(seq_len(max_ord), function(k) sprintf("<th>%s<sup>%d</sup>y</th>", sym, k), character(1)), collapse = ""))
  grid <- matrix("", nrow = total_rows, ncol = max_ord + 2L)
  for (i in seq_len(n)) { r <- 2L * i - 1L; grid[r, 1L] <- sprintf("x<sub>%d</sub>", i - 1L); grid[r, 2L] <- sprintf("y<sub>%d</sub>", i - 1L) }
  for (k in seq_len(max_ord)) {
    if (method == "forward") for (i in seq_len(n - k)) grid[(2L * i - 1L) + k, k + 2L] <- sprintf("&Delta;<sup>%d</sup>y<sub>%d</sub>", k, i - 1L)
    else for (i in (k + 1L):n) grid[(2L * i - 1L) - k, k + 2L] <- sprintf("&nabla;<sup>%d</sup>y<sub>%d</sub>", k, i - 1L)
  }
  body_rows <- vapply(seq_len(total_rows), function(r) {
    tds <- vapply(seq_len(max_ord + 2L), function(c_i) if (!nzchar(grid[r, c_i])) "<td class='zig-blank'></td>" else sprintf("<td class='zig-cell'>%s</td>", grid[r, c_i]), character(1))
    sprintf("<tr>%s</tr>", paste(tds, collapse = ""))
  }, character(1))
  sprintf("<div class='table-responsive'><table class='table zig-table'><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>", headers, paste(body_rows, collapse = ""))
}

build_numeric_zigzag_html <- function(x, y, ord = length(x) - 1L, method = c("forward", "backward"), highlight = TRUE) {
  method <- match.arg(method)
  n <- length(x); ord <- max(1L, min(as.integer(ord), n - 1L))
  sym <- if (method == "forward") "&Delta;" else "&nabla;"
  tbl <- if (method == "forward") forward_diff_table(y) else backward_diff_table(y)
  total_rows <- 2L * n - 1L
  headers <- paste0("<th>x</th><th>y</th>", paste(vapply(seq_len(ord), function(k) sprintf("<th>%s<sup>%d</sup>y</th>", sym, k), character(1)), collapse = ""))
  grid <- matrix("", nrow = total_rows, ncol = ord + 2L)
  hi <- matrix(FALSE, nrow = total_rows, ncol = ord + 2L)
  lbl_k <- matrix(0L, nrow = total_rows, ncol = ord + 2L); lbl_i <- matrix(0L, nrow = total_rows, ncol = ord + 2L)
  for (i in seq_len(n)) {
    r <- 2L * i - 1L; grid[r, 1L] <- fmt_clean(x[i]); grid[r, 2L] <- fmt_num(y[i], 4)
    if (highlight && ((method == "forward" && i == 1L) || (method == "backward" && i == n))) { hi[r, 2L] <- TRUE; lbl_i[r, 2L] <- i - 1L }
  }
  for (k in seq_len(ord)) {
    for (i in seq_len(n)) {
      v <- tbl[i, k + 1L]; if (is.na(v)) next
      r <- if (method == "forward") (2L * i - 1L) + k else (2L * i - 1L) - k
      if (r < 1L || r > total_rows) next
      grid[r, k + 2L] <- fmt_num(v, 4)
      if (highlight && ((method == "forward" && i == 1L) || (method == "backward" && i == n))) { hi[r, k + 2L] <- TRUE; lbl_k[r, k + 2L] <- k; lbl_i[r, k + 2L] <- i - 1L }
    }
  }
  body_rows <- vapply(seq_len(total_rows), function(r) {
    tds <- vapply(seq_len(ord + 2L), function(c_i) {
      val <- grid[r, c_i]
      if (!nzchar(val)) "<td class='zig-blank'></td>"
      else if (hi[r, c_i]) sprintf("<td class='zig-cell'>%s</td>", mark_circled_diff(val, method, lbl_k[r, c_i], lbl_i[r, c_i]))
      else sprintf("<td class='zig-cell'>%s</td>", val)
    }, character(1))
    sprintf("<tr>%s</tr>", paste(tds, collapse = ""))
  }, character(1))
  sprintf("<div class='table-responsive'><table class='table zig-table'><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>", headers, paste(body_rows, collapse = ""))
}

build_diff_entries_html <- function(x, y, ord = length(x) - 1L, method = c("forward", "backward")) {
  method <- match.arg(method); n <- length(y); ord <- max(1L, min(as.integer(ord), n - 1L))
  sym <- if (method == "forward") "&Delta;" else "&nabla;"
  tbl <- if (method == "forward") forward_diff_table(y) else backward_diff_table(y)
  items <- character(0)
  for (k in seq_len(ord)) {
    for (i in seq_len(n)) {
      v <- tbl[i, k + 1L]; if (is.na(v)) next
      if (method == "forward" && i + k <= n) items <- c(items, sprintf("<li>%s<sup>%d</sup>y<sub>%d</sub> = %s &minus; %s = <strong>%s</strong></li>", sym, k, i - 1L, fmt_num(tbl[i + 1L, k], 4), fmt_num(tbl[i, k], 4), fmt_num(v, 4)))
      else if (method == "backward" && i - k >= 1L) items <- c(items, sprintf("<li>%s<sup>%d</sup>y<sub>%d</sub> = %s &minus; %s = <strong>%s</strong></li>", sym, k, i - 1L, fmt_num(tbl[i, k], 4), fmt_num(tbl[i - 1L, k], 4), fmt_num(v, 4)))
    }
  }
  sprintf("<ul class='step-list'>%s</ul>", paste(items, collapse = ""))
}

build_method_block_html <- function(res, x, x_eval) {
  is_fwd <- identical(res$method, "forward")
  sym <- if (is_fwd) "&Delta;" else "&nabla;"
  nama_metode <- if (is_fwd) "Interpolasi Newton Maju (&Delta;)" else "Interpolasi Newton Mundur (&nabla;)"
  ref_lbl <- if (is_fwd) "0" else as.character(res$n_idx)
  
  rumus_umum <- if (is_fwd) {
    paste0("P<sub>n</sub>(x) = y<sub>0</sub> + u&Delta;y<sub>0</sub> + ", frac_html("u(u&minus;1)", "2!"), "&Delta;<sup>2</sup>y<sub>0</sub> + ", frac_html("u(u&minus;1)(u&minus;2)", "3!"), "&Delta;<sup>3</sup>y<sub>0</sub> + &hellip;")
  } else {
    paste0("P<sub>n</sub>(x) = y<sub>n</sub> + u&nabla;y<sub>n</sub> + ", frac_html("u(u+1)", "2!"), "&nabla;<sup>2</sup>y<sub>n</sub> + ", frac_html("u(u+1)(u+2)", "3!"), "&nabla;<sup>3</sup>y<sub>n</sub> + &hellip;")
  }
  
  x_next_lbl <- if (is_fwd) "x<sub>1</sub>" else sprintf("x<sub>%d</sub>", length(x) - 1L)
  x_prev_lbl <- if (is_fwd) "x<sub>0</sub>" else sprintf("x<sub>%d</sub>", length(x) - 2L)
  h_num <- if (is_fwd) (x[2] - x[1]) else (x[length(x)] - x[length(x) - 1L])
  u_num <- x_eval - res$x_ref
  
  poly_terms <- c(fmt_num(res$y_ref, 4))
  eval_terms <- c(fmt_num(res$y_ref, 4))
  running <- res$y_ref
  
  suku_html <- vapply(seq_len(res$deg), function(k) {
    fakt_str <- paste(seq_len(k), collapse = "&times;")
    u_sym_chain <- paste(vapply(0:(k - 1L), function(j) if (j == 0L) "u" else if (is_fwd) sprintf("(u&minus;%d)", j) else sprintf("(u+%d)", j), character(1)), collapse = "")
    u_vals_chain <- paste(vapply(0:(k - 1L), function(j) { val_j <- if (is_fwd) res$u - j else res$u + j; if (j == 0L) fmt_clean(val_j) else sprintf("(%s)", fmt_clean(val_j)) }, character(1)), collapse = "&times;")
    
    poly_terms <<- c(poly_terms, sprintf("%s &times; %s", frac_html(u_sym_chain, sprintf("%d!", k)), fmt_num(res$coeffs[k], 4)))
    eval_terms <<- c(eval_terms, fmt_num(res$terms_val[k], 4))
    
    prev_running <- running; running <- running + res$terms_val[k]
    sprintf("<li style='margin-bottom:8px;'><strong>Suku ke-%d</strong> (<em>%s %s<sup>%d</sup>y<sub>%s</sub></em>):<br>&bull; Pembilang: %s = %s = <strong>%s</strong><br>&bull; Penyebut: %d! = %s = <strong>%s</strong><br>&bull; Koefisien beda: %s<sup>%d</sup>y<sub>%s</sub> = <strong>%s</strong><br>&bull; Nilai suku: %s &times; %s = <strong>%s</strong><br>&bull; Akumulasi: %s + (%s) = <strong>%s</strong></li>",
            k, u_sym_chain, sym, k, ref_lbl, u_sym_chain, u_vals_chain, fmt_clean(res$prod_u[k]), k, fakt_str, fmt_clean(res$facts[k]), sym, k, ref_lbl, fmt_num(res$coeffs[k], 4), frac_html(fmt_clean(res$prod_u[k]), fmt_clean(res$facts[k])), fmt_num(res$coeffs[k], 4), fmt_num(res$terms_val[k], 4), fmt_num(prev_running, 4), fmt_num(res$terms_val[k], 4), fmt_num(running, 4))
  }, character(1))
  
  persamaan_gabungan <- sprintf(
    "P<sub>%d</sub>(x) = %s<br>P<sub>%d</sub>(%s) = %s = <strong>%s</strong>",
    res$deg, paste(poly_terms, collapse = " + "),
    res$deg, fmt_clean(x_eval), paste(eval_terms, collapse = " + "), fmt_num(res$value, 4)
  )
  
  kesimpulan <- sprintf(
    "Diperoleh estimasi y saat x = <strong>%s</strong> dengan %s adalah <strong>%s</strong> (orde %d, h = %s, u = %s, titik acuan x<sub>%s</sub> = %s).",
    fmt_clean(x_eval), nama_metode, fmt_num(res$value, 4),
    res$deg, fmt_clean(res$h), fmt_clean(res$u), ref_lbl, fmt_clean(res$x_ref)
  )
  
  sprintf(
    "<div class='step-list'>
      <div class='calc-subbox'><strong>1. Rumus Umum:</strong><br>%s</div>
      <div class='calc-subbox'><strong>2. Penentuan Interval (h) &amp; Parameter (u):</strong><br>&bull; h = %s &minus; %s = %s &minus; %s = <strong>%s</strong><br>&bull; Titik acuan: x<sub>%s</sub> = <strong>%s</strong>, y<sub>%s</sub> = <strong>%s</strong><br>&bull; u = (x &minus; x<sub>%s</sub>) / h = (%s &minus; %s) / %s = %s / %s = <strong>%s</strong></div>
      <div class='calc-subbox'><strong>3. Persamaan Polinomial &amp; Evaluasi:</strong><br>%s</div>
      <div class='calc-subbox'><strong>4. Rincian Tiap Suku (Orde 1 s.d. %d):</strong><ul style='margin:6px 0 4px 18px; padding-left:12px;'>%s</ul></div>
      <span class='final-ans'>P<sub>%d</sub>(x=%s) = %s</span>
      <div class='calc-subbox' style='margin-top:10px;'><strong>Kesimpulan:</strong> %s</div>
    </div>",
    rumus_umum, x_next_lbl, x_prev_lbl, fmt_clean(if (is_fwd) x[2] else x[length(x)]), fmt_clean(if (is_fwd) x[1] else x[length(x) - 1L]), fmt_clean(h_num),
    ref_lbl, fmt_clean(res$x_ref), ref_lbl, fmt_num(res$y_ref, 4), ref_lbl, fmt_clean(x_eval), fmt_clean(res$x_ref), fmt_clean(res$h), fmt_clean(u_num), fmt_clean(res$h), fmt_clean(res$u),
    persamaan_gabungan, res$deg, paste(suku_html, collapse = ""), res$deg, fmt_clean(x_eval), fmt_num(res$value, 4), kesimpulan
  )
}

app_css <- "
<style>
  body { background-color: #E5F0FA; color: #0f3a5f; }
  .navbar-default { background-color: #8FC9FF; border-color: #A2D2FF; }
  .navbar-default .navbar-brand, .navbar-default .navbar-nav > li > a { color: #0f3a5f; font-weight: 600; }
  .navbar-default .navbar-nav > li > a:hover, .navbar-default .navbar-nav > li > a:focus { color: #082742; background-color: #A2D2FF; }
  .navbar-default .navbar-nav > .active > a, .navbar-default .navbar-nav > .active > a:hover, .navbar-default .navbar-nav > .active > a:focus { color: #082742; background-color: #D1E8FC; font-weight: 700; }
  .math-card { background-color: #ffffff; border: 1px solid #BDE0FE; border-radius: 10px; padding: 16px 18px; margin-bottom: 16px; box-shadow: 0 2px 8px rgba(15, 58, 95, 0.06); }
  .math-title { color: #0f3a5f; font-weight: 700; border-bottom: 2px solid #8FC9FF; padding-bottom: 6px; margin-bottom: 12px; }
  .step-list { background-color: #D1E8FC; border-left: 4px solid #8FC9FF; border-radius: 6px; padding: 12px 16px; margin-top: 8px; line-height: 1.55; }
  .calc-subbox { background-color: #ffffff; border: 1px solid #BDE0FE; border-radius: 6px; padding: 10px 14px; margin: 8px 0; }
  .book-carousel { background-color: #E5F0FA; border: 1px solid #A2D2FF; border-radius: 8px; padding: 14px 16px; }
  .book-header { display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px; }
  .book-badge { background-color: #8FC9FF; color: #082742; font-weight: 700; padding: 3px 10px; border-radius: 999px; font-size: 0.85em; }
  .book-formula { background-color: #ffffff; border: 1px dashed #8FC9FF; border-radius: 6px; padding: 10px 12px; margin: 8px 0; font-weight: 500; }
  .book-nav { display: flex; justify-content: space-between; align-items: center; margin-top: 12px; gap: 10px; }
  .final-ans { display: inline-block; background-color: #BDE0FE; color: #082742; font-weight: 700; padding: 5px 12px; border-radius: 6px; margin-top: 8px; }
  .circled-wrap { display: inline-flex; align-items: center; gap: 5px; white-space: nowrap; }
  .circled-val { display: inline-block; padding: 2px 8px; border: 2px solid #dc2626; border-radius: 999px; color: #b91c1c; font-weight: 700; background: #fff5f5; }
  .diff-sym-tag { font-size: 0.85em; color: #0f3a5f; font-weight: 700; }
  .frac { display: inline-flex; flex-direction: column; align-items: center; vertical-align: middle; line-height: 1.1; margin: 0 2px; }
  .frac .num { border-bottom: 1px solid currentColor; padding: 0 3px 1px 3px; }
  .frac .den { padding: 1px 3px 0 3px; }
  .table.diff-table, .table.zig-table { border-collapse: separate; border-spacing: 0 3px; width: 100%; border: none !important; }
  .zig-table th, .diff-table th { text-align: center; background-color: transparent; color: #0f3a5f; border: none !important; border-bottom: 2px solid #8FC9FF !important; padding: 8px 10px; font-weight: 700; }
  .diff-table td { border: none !important; border-bottom: 1px solid #E5F0FA !important; padding: 7px 10px; }
  .zig-table td.zig-cell { text-align: center; vertical-align: middle; border: none !important; border-radius: 6px; background-color: #f8fcff; padding: 6px 10px; min-width: 88px; }
  .zig-table tr:hover td.zig-cell { background-color: #E5F0FA; }
  .zig-table td.zig-blank { border: none !important; background: transparent !important; padding: 4px 10px; min-width: 88px; }
</style>
"

ui <- shiny::navbarPage(
  title = "Interpolasi Newton (R Shiny)",
  header = shiny::HTML(app_css),
  shiny::tabPanel("1. Tabel Umum",
                  shiny::div(class = "math-card", shiny::div(class = "math-title", "A. Newton Maju (Δ)"), shiny::p("Digunakan untuk nilai dekat awal tabel dengan interval x seragam."), shiny::HTML(build_staggered_general_html("forward", 4L))),
                  shiny::div(class = "math-card", shiny::div(class = "math-title", "B. Newton Mundur (∇)"), shiny::p("Digunakan untuk nilai dekat akhir tabel dengan interval x seragam."), shiny::HTML(build_staggered_general_html("backward", 4L)))),
  shiny::tabPanel("2. Tabel Beda Hingga",
                  shiny::sidebarLayout(
                    shiny::sidebarPanel(
                      shiny::radioButtons("method_t2", "Jenis Tabel:", choices = c("Newton Maju (Δ)" = "forward", "Newton Mundur (∇)" = "backward"), selected = "backward"),
                      shiny::h4("Input Data (i, xi, yi)"), rhandsontable::rHandsontableOutput("data_table"), shiny::br(),
                      shiny::fluidRow(shiny::column(6, shiny::actionButton("add_row", "+ Tambah Baris", width = "100%")), shiny::column(6, shiny::actionButton("del_row", "- Hapus Baris", width = "100%"))),
                      shiny::br(), shiny::uiOutput("order_t2_ui"), shiny::helpText("Baris kosong diabaikan, bukan 0.")
                    ),
                    shiny::mainPanel(
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Tabel Beda Hingga"), shiny::uiOutput("t2_zigzag_ui")),
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Uraian Proses Setiap Isi Tabel Beda"), shiny::uiOutput("t2_steps_ui"))
                    )
                  )),
  shiny::tabPanel("3. Perhitungan & Perbandingan",
                  shiny::sidebarLayout(
                    shiny::sidebarPanel(
                      shiny::numericInput("x_eval", "Titik Evaluasi (x):", value = 2.0, step = 0.05),
                      shiny::uiOutput("deg_t3_ui"), shiny::actionButton("calc_btn", "Hitung Maju & Mundur", class = "btn-primary", width = "100%"),
                      shiny::hr(), shiny::uiOutput("alert_h_t3")
                    ),
                    shiny::mainPanel(
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Newton Maju (Δ)"), shiny::uiOutput("fwd_proc_ui")),
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Newton Mundur (∇)"), shiny::uiOutput("bwd_proc_ui")),
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Perbandingan Hasil"), shiny::uiOutput("compare_ui"))
                    )
                  )),
  shiny::tabPanel("4. Perbandingan Metode",
                  shiny::div(class = "math-card", shiny::div(class = "math-title", "Slide Ringkasan Metode"), shiny::uiOutput("book_slide_ui"),
                             shiny::div(class = "book-nav", shiny::actionButton("prev_slide", "◀ Sebelumnya"), shiny::textOutput("slide_indicator", inline = TRUE), shiny::actionButton("next_slide", "Berikutnya ▶"))),
                  shiny::div(class = "math-card", shiny::div(class = "math-title", "Tabel Perbandingan Umum"), shiny::uiOutput("tbl_compare_all"))),
  shiny::tabPanel("5. Grafik Interpolasi",
                  shiny::sidebarLayout(
                    shiny::sidebarPanel(
                      shiny::checkboxInput("show_points", "Tampilkan titik data (xi, yi)", value = TRUE),
                      shiny::checkboxInput("show_eval_pt", "Tampilkan titik evaluasi x", value = TRUE),
                      shiny::checkboxInput("show_labels", "Tampilkan label koordinat di grafik", value = TRUE),
                      shiny::hr(), shiny::helpText("Grafik mengikuti data (sel kosong diabaikan) dan hasil perhitungan dari Menu 3.")
                    ),
                    shiny::mainPanel(
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Kurva Polinomial Interpolasi"), shiny::plotOutput("plot_compare", height = "400px")),
                      shiny::div(class = "math-card", shiny::div(class = "math-title", "Keterangan & Interpretasi Grafik"), shiny::uiOutput("plot_caption_ui"))
                    )
                  ))
)

server <- function(input, output, session) {
  rv <- shiny::reactiveValues(df = data.frame(i = 0:4, xi = c(0.1, 0.6, 1.1, 1.6, 2.1), yi = c(1.1052, 1.8221, 3.0042, 4.9530, 8.1662), stringsAsFactors = FALSE))
  shiny::observeEvent(input$data_table, { df_new <- rhandsontable::hot_to_r(input$data_table); if (!is.null(df_new) && ncol(df_new) >= 3) rv$df <- reindex_df(df_new[, c("i", "xi", "yi"), drop = FALSE]) })
  shiny::observeEvent(input$add_row, { rv$df <- reindex_df(rbind(rv$df, data.frame(i = nrow(rv$df), xi = NA_real_, yi = NA_real_, stringsAsFactors = FALSE))) })
  shiny::observeEvent(input$del_row, { if (nrow(rv$df) > 2) rv$df <- reindex_df(rv$df[-nrow(rv$df), , drop = FALSE]) })
  output$data_table <- rhandsontable::renderRHandsontable({ rhandsontable::rhandsontable(rv$df, rowHeaders = FALSE, stretchH = "all") %>% rhandsontable::hot_col("i", format = "0", readOnly = TRUE) %>% rhandsontable::hot_col("xi", format = "0.0000") %>% rhandsontable::hot_col("yi", format = "0.0000") })
  clean_data <- shiny::reactive({ d <- rv$df[!is.na(rv$df$xi) & !is.na(rv$df$yi), , drop = FALSE]; list(x = as.numeric(d$xi), y = as.numeric(d$yi)) })
  output$order_t2_ui <- shiny::renderUI({ max_d <- max(1L, length(clean_data()$x) - 1L); shiny::sliderInput("ord_t2", "Orde / Kolom Beda:", min = 1, max = max_d, value = max_d, step = 1) })
  output$deg_t3_ui <- shiny::renderUI({ max_d <- max(1L, length(clean_data()$x) - 1L); shiny::sliderInput("deg_t3", "Orde Pₙ(x):", min = 1, max = max_d, value = max_d, step = 1) })
  output$t2_zigzag_ui <- shiny::renderUI({ d <- clean_data(); shiny::validate(shiny::need(length(d$x) >= 2, "Minimal 2 baris data.")); shiny::HTML(build_numeric_zigzag_html(d$x, d$y, input$ord_t2 %||% (length(d$x) - 1L), input$method_t2, TRUE)) })
  output$t2_steps_ui <- shiny::renderUI({ d <- clean_data(); shiny::validate(shiny::need(length(d$x) >= 2, "Minimal 2 baris data.")); shiny::HTML(build_diff_entries_html(d$x, d$y, input$ord_t2 %||% (length(d$x) - 1L), input$method_t2)) })
  
  hasil_t3 <- shiny::eventReactive(input$calc_btn, {
    d <- clean_data(); shiny::validate(shiny::need(length(d$x) >= 2, "Minimal 2 baris data."), shiny::need(!is.na(input$x_eval), "Isi x evaluasi."))
    deg <- input$deg_t3 %||% (length(d$x) - 1L)
    h_ok <- max(abs(diff(d$x) - mean(diff(d$x)))) < 1e-6
    list(x = d$x, y = d$y, x_eval = input$x_eval, deg = deg, h_ok = h_ok, fwd = eval_newton(d$x, d$y, input$x_eval, deg, "forward"), bwd = eval_newton(d$x, d$y, input$x_eval, deg, "backward"))
  }, ignoreNULL = FALSE)
  
  output$alert_h_t3 <- shiny::renderUI({ if (!isTRUE(hasil_t3()$h_ok)) shiny::div(class = "alert alert-warning", "Interval xi tidak seragam.") })
  output$fwd_proc_ui <- shiny::renderUI({ r <- hasil_t3(); shiny::HTML(build_method_block_html(r$fwd, r$x, r$x_eval)) })
  output$bwd_proc_ui <- shiny::renderUI({ r <- hasil_t3(); shiny::HTML(build_method_block_html(r$bwd, r$x, r$x_eval)) })
  
  output$compare_ui <- shiny::renderUI({
    r <- hasil_t3(); sel <- abs(r$fwd$value - r$bwd$value); mid_x <- mean(range(r$x))
    posisi_txt <- if (abs(r$x_eval - mid_x) <= 0.25 * (max(r$x) - min(r$x))) "berada di sekitar tengah tabel, sehingga kedua metode memberikan jarak acuan yang relatif berimbang."
    else if (r$x_eval >= mid_x) "lebih dekat ke akhir tabel (xn), sehingga Newton Mundur memiliki |u| lebih kecil dan lebih efisien."
    else "lebih dekat ke awal tabel (x0), sehingga Newton Maju memiliki |u| lebih kecil dan lebih efisien."
    shiny::HTML(sprintf("<table class='table diff-table'><thead><tr><th>Metode</th><th>Nilai u</th><th>P<sub>%d</sub>(%.4f)</th></tr></thead><tbody><tr><td>Newton Maju (&Delta;)</td><td>%s</td><td><strong>%s</strong></td></tr><tr><td>Newton Mundur (&nabla;)</td><td>%s</td><td><strong>%s</strong></td></tr><tr><td colspan='2'>Selisih Mutlak |P<sub>maju</sub> &minus; P<sub>mundur</sub>|</td><td>%s</td></tr></tbody></table><div class='step-list' style='margin-top:10px;'><strong>Kesimpulan Perbandingan:</strong> Diperoleh estimasi y saat x = <strong>%s</strong> dengan Newton Maju dan Newton Mundur sama-sama <strong>%s</strong> (selisih %s akibat pembulatan), dan titik evaluasi %s</div>",
                        r$deg, r$x_eval, fmt_clean(r$fwd$u), fmt_num(r$fwd$value, 4), fmt_clean(r$bwd$u), fmt_num(r$bwd$value, 4), fmt_num(sel, 6), fmt_clean(r$x_eval), fmt_num(r$fwd$value, 4), fmt_num(sel, 6), posisi_txt))
  })
  
  eval_lagrange <- function(x, y, xe) { n <- length(x); L <- vapply(seq_len(n), function(i) { idx <- setdiff(seq_len(n), i); prod((xe - x[idx]) / (x[i] - x[idx])) }, numeric(1)); list(L = L, terms = L * y, value = sum(L * y)) }
  eval_central_preview <- function(x, y, xe) {
    n <- length(x); h <- x[2] - x[1]; c_idx <- if (n %% 2 == 1) (n %/% 2) + 1L else (n %/% 2); x0 <- x[c_idx]; p <- (xe - x0) / h; tbl <- forward_diff_table(y)
    d_at <- function(k, s) { r <- c_idx + s; if (r >= 1 && r <= n && (k + 1) <= n && !is.na(tbl[r, k + 1])) tbl[r, k + 1] else 0 }
    y0 <- d_at(0, 0)
    gf <- y0 + p * d_at(1, 0) + (p * (p - 1) / 2) * d_at(2, -1) + (p * (p - 1) * (p + 1) / 6) * d_at(3, -1) + (p * (p - 1) * (p + 1) * (p - 2) / 24) * d_at(4, -2)
    gb <- y0 + p * d_at(1, -1) + (p * (p + 1) / 2) * d_at(2, -1) + (p * (p + 1) * (p - 1) / 6) * d_at(3, -2) + (p * (p + 1) * (p - 1) * (p + 2) / 24) * d_at(4, -2)
    st <- y0 + p * ((d_at(1, 0) + d_at(1, -1)) / 2) + (p^2 / 2) * d_at(2, -1) + (p * (p^2 - 1) / 6) * ((d_at(3, -1) + d_at(3, -2)) / 2) + (p^2 * (p^2 - 1) / 24) * d_at(4, -2)
    list(x0 = x0, h = h, p = p, y0 = y0, gf = gf, gb = gb, st = st, d_at = d_at)
  }
  
  slide_idx <- shiny::reactiveVal(1L)
  shiny::observeEvent(input$prev_slide, { cur <- slide_idx(); slide_idx(if (cur <= 1L) 6L else cur - 1L) })
  shiny::observeEvent(input$next_slide, { cur <- slide_idx(); slide_idx(if (cur >= 6L) 1L else cur + 1L) })
  output$slide_indicator <- shiny::renderText({ sprintf("Halaman %d dari 6", slide_idx()) })
  
  output$book_slide_ui <- shiny::renderUI({
    r <- hasil_t3(); x <- r$x; y <- r$y; xe <- r$x_eval; lag <- eval_lagrange(x, y, xe); cen <- eval_central_preview(x, y, xe); idx <- slide_idx(); n <- length(x)
    konten <- switch(
      as.character(idx),
      "1" = list(j = "1. Interpolasi Newton Maju (Δ)", m = "Titik acuan awal (x<sub>0</sub>) dengan selisih maju (&Delta;).", f = paste0("P<sub>n</sub>(x) = y<sub>0</sub> + u&Delta;y<sub>0</sub> + ", frac_html("u(u&minus;1)", "2!"), "&Delta;<sup>2</sup>y<sub>0</sub> + &hellip;"), c = build_method_block_html(r$fwd, x, xe)),
      "2" = list(j = "2. Interpolasi Newton Mundur (∇)", m = "Titik acuan akhir (x<sub>n</sub>) dengan selisih mundur (&nabla;).", f = paste0("P<sub>n</sub>(x) = y<sub>n</sub> + u&nabla;y<sub>n</sub> + ", frac_html("u(u+1)", "2!"), "&nabla;<sup>2</sup>y<sub>n</sub> + &hellip;"), c = build_method_block_html(r$bwd, x, xe)),
      "3" = {
        run_lag <- 0
        suku_html <- paste(vapply(seq_len(n), function(i) {
          idx_j <- setdiff(seq_len(n), i)
          num_str <- paste(sprintf("(%.4f &minus; %.4f)", xe, x[idx_j]), collapse = "&times;")
          den_str <- paste(sprintf("(%.4f &minus; %.4f)", x[i], x[idx_j]), collapse = "&times;")
          prev_l <- run_lag; run_lag <<- run_lag + lag$terms[i]
          sprintf("<li style='margin-bottom:8px;'><strong>Suku ke-%d</strong>: L<sub>%d</sub>(%.4f) = %s / %s = <strong>%.6f</strong> &rarr; L<sub>%d</sub>&middot;y<sub>%d</sub> = <strong>%.4f</strong> (Akumulasi: <strong>%.4f</strong>)</li>", i, i - 1L, xe, num_str, den_str, lag$L[i], i - 1L, i - 1L, lag$terms[i], run_lag)
        }, character(1)), collapse = "")
        pers_lag <- paste(sprintf("%.6f&times;%.4f", lag$L, y), collapse = " + ")
        kes_lag <- sprintf("Diperoleh estimasi y saat x = <strong>%s</strong> dengan Interpolasi Lagrange adalah <strong>%s</strong> (derajat %d).", fmt_clean(xe), fmt_num(lag$value, 4), n - 1L)
        list(j = "3. Interpolasi Lagrange", m = "Polinomial basis L<sub>i</sub>(x); berlaku untuk interval x sama maupun tidak seragam.",
             f = paste0("P<sub>n</sub>(x) = &Sigma; L<sub>i</sub>(x)&middot;y<sub>i</sub>"),
             c = sprintf("<div class='calc-subbox'><strong>Persamaan:</strong> P<sub>%d</sub>(%.4f) = %s = <strong>%.4f</strong></div><div class='calc-subbox'><ul style='margin:6px 0;'>%s</ul></div><span class='final-ans'>P<sub>%d</sub>(x=%.4f) = %.4f</span><div class='calc-subbox' style='margin-top:10px;'><strong>Kesimpulan:</strong> %s</div>", n - 1L, xe, pers_lag, lag$value, suku_html, n - 1L, xe, lag$value, kes_lag))
      },
      "4" = {
        p <- cen$p; t0 <- cen$y0; t1 <- p * cen$d_at(1, 0); t2 <- (p * (p - 1) / 2) * cen$d_at(2, -1); t3 <- (p * (p - 1) * (p + 1) / 6) * cen$d_at(3, -1); t4 <- (p * (p - 1) * (p + 1) * (p - 2) / 24) * cen$d_at(4, -2)
        pers_gf <- sprintf("P(x) = %.4f + p&Delta;y<sub>0</sub> + %s&Delta;<sup>2</sup>y<sub>&minus;1</sub> + %s&Delta;<sup>3</sup>y<sub>&minus;1</sub> + %s&Delta;<sup>4</sup>y<sub>&minus;2</sub><br>P(%.4f) = %.4f + %.4f + %.4f + %.4f + %.4f = <strong>%.4f</strong>", t0, frac_html("p(p&minus;1)", "2!"), frac_html("p(p&minus;1)(p+1)", "3!"), frac_html("p(p&minus;1)(p+1)(p&minus;2)", "4!"), xe, t0, t1, t2, t3, t4, cen$gf)
        kes_gf <- sprintf("Diperoleh estimasi y saat x = <strong>%s</strong> dengan Interpolasi Gauss Maju adalah <strong>%s</strong> (x<sub>0</sub>=%s, h=%s, p=%s).", fmt_clean(xe), fmt_num(cen$gf, 4), fmt_clean(cen$x0), fmt_clean(cen$h), fmt_clean(p))
        list(j = "4. Interpolasi Gauss Maju", m = "Titik acuan tengah dengan jalur zig-zag ke arah maju.", f = paste0("P(x) = y<sub>0</sub> + p&Delta;y<sub>0</sub> + ", frac_html("p(p&minus;1)", "2!"), "&Delta;<sup>2</sup>y<sub>&minus;1</sub> + &hellip;"),
             c = sprintf("<div class='calc-subbox'>%s</div><div class='calc-subbox'>Suku 0..4: %.4f, %.4f, %.4f, %.4f, %.4f</div><span class='final-ans'>P(x=%.4f) = %.4f</span><div class='calc-subbox' style='margin-top:10px;'><strong>Kesimpulan:</strong> %s</div>", pers_gf, t0, t1, t2, t3, t4, xe, cen$gf, kes_gf))
      },
      "5" = {
        p <- cen$p; t0 <- cen$y0; t1 <- p * cen$d_at(1, -1); t2 <- (p * (p + 1) / 2) * cen$d_at(2, -1); t3 <- (p * (p + 1) * (p - 1) / 6) * cen$d_at(3, -2); t4 <- (p * (p + 1) * (p - 1) * (p + 2) / 24) * cen$d_at(4, -2)
        pers_gb <- sprintf("P(x) = %.4f + p&Delta;y<sub>&minus;1</sub> + %s&Delta;<sup>2</sup>y<sub>&minus;1</sub> + %s&Delta;<sup>3</sup>y<sub>&minus;2</sub> + %s&Delta;<sup>4</sup>y<sub>&minus;2</sub><br>P(%.4f) = %.4f + %.4f + %.4f + %.4f + %.4f = <strong>%.4f</strong>", t0, frac_html("p(p+1)", "2!"), frac_html("p(p+1)(p&minus;1)", "3!"), frac_html("p(p+1)(p&minus;1)(p+2)", "4!"), xe, t0, t1, t2, t3, t4, cen$gb)
        kes_gb <- sprintf("Diperoleh estimasi y saat x = <strong>%s</strong> dengan Interpolasi Gauss Mundur adalah <strong>%s</strong> (x<sub>0</sub>=%s, h=%s, p=%s).", fmt_clean(xe), fmt_num(cen$gb, 4), fmt_clean(cen$x0), fmt_clean(cen$h), fmt_clean(p))
        list(j = "5. Interpolasi Gauss Mundur", m = "Titik acuan tengah dengan jalur zig-zag ke arah mundur.", f = paste0("P(x) = y<sub>0</sub> + p&Delta;y<sub>&minus;1</sub> + ", frac_html("p(p+1)", "2!"), "&Delta;<sup>2</sup>y<sub>&minus;1</sub> + &hellip;"),
             c = sprintf("<div class='calc-subbox'>%s</div><div class='calc-subbox'>Suku 0..4: %.4f, %.4f, %.4f, %.4f, %.4f</div><span class='final-ans'>P(x=%.4f) = %.4f</span><div class='calc-subbox' style='margin-top:10px;'><strong>Kesimpulan:</strong> %s</div>", pers_gb, t0, t1, t2, t3, t4, xe, cen$gb, kes_gb))
      },
      "6" = {
        p <- cen$p; avg_d1 <- (cen$d_at(1, 0) + cen$d_at(1, -1)) / 2; avg_d3 <- (cen$d_at(3, -1) + cen$d_at(3, -2)) / 2
        t0 <- cen$y0; t1 <- p * avg_d1; t2 <- (p^2 / 2) * cen$d_at(2, -1); t3 <- (p * (p^2 - 1) / 6) * avg_d3; t4 <- (p^2 * (p^2 - 1) / 24) * cen$d_at(4, -2)
        pers_st <- sprintf("P(x) = %.4f + p(%s) + %s&Delta;<sup>2</sup>y<sub>&minus;1</sub> + %s(%s) + %s&Delta;<sup>4</sup>y<sub>&minus;2</sub><br>P(%.4f) = %.4f + %.4f + %.4f + %.4f + %.4f = <strong>%.4f</strong>", t0, frac_html("&Delta;y<sub>0</sub>+&Delta;y<sub>&minus;1</sub>", "2"), frac_html("p<sup>2</sup>", "2!"), frac_html("p(p<sup>2</sup>&minus;1)", "3!"), frac_html("&Delta;<sup>3</sup>y<sub>&minus;1</sub>+&Delta;<sup>3</sup>y<sub>&minus;2</sub>", "2"), frac_html("p<sup>2</sup>(p<sup>2</sup>&minus;1)", "4!"), xe, t0, t1, t2, t3, t4, cen$st)
        kes_st <- sprintf("Diperoleh estimasi y saat x = <strong>%s</strong> dengan Interpolasi Stirling adalah <strong>%s</strong> (x<sub>0</sub>=%s, h=%s, p=%s).", fmt_clean(xe), fmt_num(cen$st, 4), fmt_clean(cen$x0), fmt_clean(cen$h), fmt_clean(p))
        list(j = "6. Interpolasi Stirling", m = "Rata-rata Gauss Maju dan Gauss Mundur agar simetris terhadap x<sub>0</sub>.", f = paste0("P(x) = y<sub>0</sub> + p ", frac_html("&Delta;y<sub>0</sub>+&Delta;y<sub>&minus;1</sub>", "2"), " + &hellip;"),
             c = sprintf("<div class='calc-subbox'>%s</div><div class='calc-subbox'>Rata-rata &Delta;y=%.4f, &Delta;<sup>3</sup>y=%.4f &rarr; Suku 0..4: %.4f, %.4f, %.4f, %.4f, %.4f</div><span class='final-ans'>P(x=%.4f) = %.4f</span><div class='calc-subbox' style='margin-top:10px;'><strong>Kesimpulan:</strong> %s</div>", pers_st, avg_d1, avg_d3, t0, t1, t2, t3, t4, xe, cen$st, kes_st))
      }
    )
    shiny::HTML(sprintf("<div class='book-carousel'><div class='book-header'><h4 style='margin:0;'>%s</h4><span class='book-badge'>Halaman %d / 6</span></div><p><strong>Materi:</strong> %s</p><div class='book-formula'>%s</div><div class='step-list'><strong>Perhitungan Data Saat Ini:</strong><br>%s</div></div>", konten$j, idx, konten$m, konten$f, konten$c))
  })
  
  output$tbl_compare_all <- shiny::renderUI({
    r <- hasil_t3(); lag <- eval_lagrange(r$x, r$y, r$x_eval); cen <- eval_central_preview(r$x, r$y, r$x_eval)
    vals <- c(r$fwd$value, r$bwd$value, lag$value, cen$gf, cen$gb, cen$st); ref <- vals[1]
    rows_html <- paste(vapply(seq_along(vals), function(i) sprintf("<tr><td>%s</td><td><strong>%s</strong></td><td>%s</td></tr>", c("Newton Maju", "Newton Mundur", "Lagrange", "Gauss Maju", "Gauss Mundur", "Stirling")[i], fmt_num(vals[i], 4), fmt_num(abs(vals[i] - ref), 6)), character(1)), collapse = "")
    shiny::HTML(sprintf("<table class='table diff-table'><thead><tr><th>Metode</th><th>Nilai P(%.4f)</th><th>Selisih vs Newton Maju</th></tr></thead><tbody>%s</tbody></table><div class='step-list'>Rentang selisih maksimum: <strong>%s</strong>.</div>", r$x_eval, rows_html, fmt_num(max(vals) - min(vals), 6)))
  })
  
  output$plot_compare <- shiny::renderPlot({
    r <- hasil_t3(); gx <- seq(min(c(r$x, r$x_eval)), max(c(r$x, r$x_eval)), length.out = 250)
    gy <- sapply(gx, function(xg) eval_newton(r$x, r$y, xg, r$deg, "forward")$value); y_eval_val <- r$fwd$value
    x_range <- range(c(r$x, r$x_eval)); y_range <- range(c(gy, r$y, y_eval_val)); pad_y <- max(diff(y_range), 1e-6)
    par(mar = c(4.8, 4.8, 3.5, 1.5))
    plot(gx, gy, type = "l", lwd = 2.5, col = "#0f3a5f", ylim = y_range + c(-0.08, 0.12) * pad_y, xlab = "Nilai x (xi)", ylab = "Nilai y / P(x)", main = sprintf("Kurva Interpolasi Newton Orde %d (h = %s)", r$deg, fmt_clean(r$fwd$h)))
    grid(col = "#BDE0FE", lty = "solid"); lines(gx, gy, lwd = 2.5, col = "#0f3a5f")
    if (isTRUE(input$show_points)) { points(r$x, r$y, pch = 19, col = "#082742", cex = 1.35); if (isTRUE(input$show_labels)) text(r$x, r$y, labels = sprintf("(%s, %s)", fmt_clean(r$x), fmt_num(r$y, 2)), pos = 3, cex = 0.8, col = "#082742") }
    if (isTRUE(input$show_eval_pt)) {
      abline(v = r$x_eval, col = "#dc2626", lty = 2, lwd = 1.2); points(r$x_eval, y_eval_val, pch = 17, col = "#dc2626", cex = 1.8)
      if (isTRUE(input$show_labels)) { near_left <- (r$x_eval - x_range[1]) <= 0.12 * max(diff(x_range), 1e-6); text(r$x_eval, y_eval_val, labels = sprintf("P%d(x=%s) = %s", r$deg, fmt_clean(r$x_eval), fmt_num(y_eval_val, 4)), pos = if (near_left) 4 else 2, offset = 0.7, cex = 0.88, col = "#b91c1c", font = 2) }
    }
    legend("topleft", legend = c(sprintf("Kurva P_%d(x)", r$deg), "Titik data (xi, yi)", "Titik evaluasi (x, P(x))", "Garis vertikal x evaluasi"), col = c("#0f3a5f", "#082742", "#dc2626", "#dc2626"), lty = c(1, NA, NA, 2), pch = c(NA, 19, 17, NA), lwd = c(2.5, NA, NA, 1.2), bg = "white", cex = 0.88)
  })
  
  output$plot_caption_ui <- shiny::renderUI({
    r <- hasil_t3(); min_x <- min(r$x); max_x <- max(r$x); xe <- r$x_eval
    status_domain <- if (xe < min_x || xe > max_x) "ekstrapolasi" else "interpolasi"
    shiny::HTML(sprintf("<div class='step-list'>Titik evaluasi x = %s berada pada area <strong>%s</strong> (rentang x: %s s.d. %s), nilai taksiran <strong>P<sub>%d</sub>(x=%s) = %s</strong>.</div>", fmt_clean(xe), status_domain, fmt_clean(min_x), fmt_clean(max_x), r$deg, fmt_clean(xe), fmt_num(r$fwd$value, 4)))
  })
}

shiny::shinyApp(ui = ui, server = server)