library(shiny)
library(tidyverse)
library(readxl)
library(cowplot)
library(ggprism)
library(tidyplots)
library(zip)
library(colourpicker)

MY_DEFAULT_COLORS <- c("#737373", "#00BF7D", "#76008F", "#FF8800")
SIGNIFICANCE_LEVEL <- 0.05
PLOT_MARGIN_PT <- 24

ui <- fluidPage(
  titlePanel("Plot your flow cytometry data from Excel: FAST!"),

  sidebarLayout(
    sidebarPanel(
      fileInput("file", "1. Upload Excel File", accept = c(".xls", ".xlsx")),
      uiOutput("sheet_selector"),
      tags$hr(),

      uiOutput("grouping_selector"),
      actionButton("reset_grouping", "Reset grouping selection", class = "btn-default btn-sm"),
      uiOutput("group_order_controls"),
      tags$hr(),

      checkboxGroupInput("selected_vars", "3. Select Variables:", choices = character(0)),
      actionButton("select_all_vars", "Select all variables", class = "btn-default btn-sm"),
      actionButton("deselect_all_vars", "Deselect all variables", class = "btn-default btn-sm"),
      checkboxInput("show_legend", "Display Legend", value = FALSE),

      tags$hr(),
      tags$b("Preview"),
      selectInput("preview_var", "Preview variable:", choices = character(0)),

      tags$hr(),
      tags$b("Statistics"),
      selectInput(
        "stat_test", "Test",
        choices = c("Automatic" = "auto", "Welch t-test" = "welch",
                    "One-way ANOVA + Tukey HSD" = "tukey",
                    "Wilcoxon rank-sum test" = "wilcoxon", "Off" = "off")
      ),
      selectInput("p_visibility", "Comparisons on plot",
                  choices = c("Only significant" = "significant", "All tested" = "all")),
      selectInput("p_labels", "P-value labels",
                  choices = c("Numeric p-values" = "number", "Significance stars" = "stars")),

      tags$hr(),
      tags$b("Dimensions & Aesthetics"),
      sliderInput("bar_width", "Width per Bar (cm)", min = 0.3, max = 1.5, value = 0.6, step = 0.1),
      sliderInput("plot_height", "Plot Height (cm)", min = 3, max = 15, value = 6),

      checkboxInput("use_custom_group_colors", "Custom group colors (override defaults)", value = FALSE),
      uiOutput("group_color_pickers"),

      tags$hr(),
      downloadButton("download_combined_pdf", "Download Selected (PDF + Legend ZIP)", class = "btn-success"),
      tags$br(), tags$br(),
      downloadButton("download_all_png", "Download Selected (PNG ZIP + Legend)", class = "btn-primary")
    ),

    mainPanel(
      tabsetPanel(
        tabPanel("Preview", plotOutput("big_plot", height = "1200px", width = '1200px')),
        tabPanel("Data Preview", textOutput("import_notes"), tableOutput("table_preview")),
        tabPanel("Statistics", textOutput("stat_details"), tableOutput("stat_table")),
        tabPanel("Help & Formatting",
                 fluidRow(
                   column(12,
                          h3("Excel Formatting Guide"),
                          tableOutput("example_table"),
                          p("Choose one or more grouping columns. Clear the grouping selection to plot all rows together."),
                          p("Measurement columns may contain numbers, decimal commas, or percentages written as text. Use consistent units within each column."),
                          h3("Statistical comparisons"),
                          p("Tests compare independent groups within each measurement. Automatic uses Welch's t-test for two eligible groups and one-way ANOVA with Tukey HSD comparisons for three or more."),
                          p("Groups need at least two finite measurements at or above zero, matching the data used for the bars. Tukey HSD adjusts for all pairs. Welch and Wilcoxon use Holm adjustment when there are multiple pairs. Wilcoxon uses the normal approximation."),
                          p("One to four stars indicate p-values below 0.05, 0.01, 0.001, and 0.0001, respectively. NS indicates p ≥ 0.05. The Statistics tab shows every completed comparison for the previewed measurement.")
                   )
                 )
        )
      )
    )
  )
)

is_identifier_column <- function(column) {
  key <- gsub("[^a-z0-9]", "", tolower(column))
  key %in% c(
    "id", "sampleid", "sampleidentifier", "samplename", "specimenid", "subjectid",
    "patientid", "tubeid", "tubename", "tubenumber", "filename", "wellid"
  )
}

parse_measurement <- function(x) {
  if (is.character(x)) {
    x <- str_trim(x)
    x <- str_remove(x, "%$")
    x <- str_replace_all(x, ",", ".")
    x <- suppressWarnings(as.numeric(x))
  }
  x[!is.finite(x)] <- NA_real_
  x
}

group_labels <- function(data, columns) {
  if (length(columns) == 0L) return(rep("All", nrow(data)))

  labels <- lapply(data[columns], function(x) {
    x <- str_replace_all(as.character(x), "[\u200b\u200c\u200d\ufeff]", "")
    x <- str_trim(x)
    x[x %in% c("", "NA", "_", "__", "-", "--")] <- NA_character_
    x
  })

  if (length(labels) == 1L) {
    x <- labels[[1]]
    missing_label <- tail(make.unique(c(unique(x[!is.na(x)]), "(Missing)")), 1L)
    x[is.na(x)] <- missing_label
    return(x)
  }

  # Quoting each component keeps separators in a workbook cell from merging groups.
  parts <- lapply(labels, function(x) {
    quoted <- encodeString(x, quote = '"', na.encode = FALSE)
    replace(quoted, is.na(x), "(Missing)")
  })
  do.call(paste, c(unname(parts), sep = " / "))
}

filename_stem <- function(x) {
  substr(gsub("[^A-Za-z0-9_-]", "_", x), 1L, 100L)
}

png_filenames <- function(variables) {
  stems <- filename_stem(variables)
  # Reserve the legend and make names distinct on case-insensitive file systems.
  unique_stems <- make.unique(tolower(c("Legend", stems)), sep = "_")[-1L]
  paste0(stems, substring(unique_stems, nchar(stems) + 1L), ".png")
}

wrap_plot_text <- function(text, width_cm, size, face = "plain") {
  if (!nzchar(text)) return(text)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  font <- grid::gpar(fontsize = size, fontface = face)
  fits <- function(line) {
    grob <- grid::textGrob(line, gp = font)
    grid::convertWidth(grid::grobWidth(grob), "cm", valueOnly = TRUE) <= width_cm
  }

  lines <- character()
  line <- ""
  for (word in str_split(str_squish(text), " ")[[1]]) {
    candidate <- if (nzchar(line)) paste(line, word) else word
    if (fits(candidate)) {
      line <- candidate
      next
    }
    if (nzchar(line)) lines <- c(lines, line)
    line <- word
    if (!fits(word)) {
      line <- ""
      for (letter in stringi::stri_split_boundaries(word, type = "character")[[1]]) {
        if (nzchar(line) && !fits(paste0(line, letter))) {
          lines <- c(lines, line)
          line <- ""
        }
        line <- paste0(line, letter)
      }
    }
  }
  paste(c(lines, line), collapse = "\n")
}

run_comparisons <- function(groups, values, method) {
  empty <- tibble(left = character(), right = character(), p = numeric())
  if (method == "off") return(list(pairs = empty, caption = "", details = "Tests are off."))

  # Match the observations used by the zero-based plot for this measurement.
  usable <- is.finite(values) & values >= 0
  samples <- split(values[usable], groups[usable])
  eligible <- lengths(samples) >= 2L
  samples <- samples[eligible]
  n <- length(samples)
  if (n < 2L) {
    details <- "No test run. At least two groups need two usable measurements each."
    return(list(pairs = empty, caption = details, details = details))
  }

  if (method == "auto") method <- if (n == 2L) "welch" else "tukey"
  indices <- combn(n, 2L)
  pairs <- tibble(left = names(samples)[indices[1L, ]], right = names(samples)[indices[2L, ]])
  adjust <- method != "tukey" && ncol(indices) > 1L
  label <- switch(method, welch = "Welch t-test", wilcoxon = "Wilcoxon rank-sum",
                  tukey = "One-way ANOVA + Tukey HSD")
  if (adjust) label <- paste0(label, " (Holm-adjusted)")

  if (method == "tukey") {
    # Numeric group keys avoid ambiguity when workbook labels contain hyphens.
    model_data <- data.frame(value = unlist(samples, use.names = FALSE),
                             group = factor(rep(seq_len(n), lengths(samples))))
    keys <- paste(indices[2L, ], indices[1L, ], sep = "-")
    has_variation <- any(vapply(samples, function(x) diff(range(x)) > 0, logical(1)))
    pairs$p <- if (has_variation) tryCatch({
      model <- stats::aov(value ~ group, data = model_data)
      stats::TukeyHSD(model, "group")$group[keys, "p adj"]
    }, error = function(e) {
      rep(NA_real_, nrow(pairs))
    }) else rep(NA_real_, nrow(pairs))
  } else {
    test <- if (method == "welch") stats::t.test else {
      function(x, y) stats::wilcox.test(x, y, exact = FALSE)
    }
    pairs$p <- vapply(seq_len(ncol(indices)), function(i) {
      pair <- indices[, i]
      tryCatch(test(samples[[pair[1L]]], samples[[pair[2L]]])$p.value,
               error = function(e) NA_real_)
    }, numeric(1))
    if (adjust) pairs$p <- stats::p.adjust(pairs$p, method = "holm")
  }

  complete <- is.finite(pairs$p)
  total <- sum(complete)
  skipped <- any(!eligible) || any(!complete)
  verdict <- if (total == 0L) {
    "No comparisons could be calculated."
  } else if (all(pairs$p[complete] >= SIGNIFICANCE_LEVEL)) {
    if (skipped) "All completed comparisons NS." else "All comparisons NS."
  } else {
    ""
  }
  notes <- c(paste0(label, "."), verdict)
  if (any(!eligible)) notes <- c(notes, "Groups with fewer than two usable values omitted.")
  if (any(!complete) && total > 0L) notes <- c(notes, "Some comparisons could not be calculated.")
  details <- paste(notes[nzchar(notes)], collapse = " ")
  list(pairs = pairs, caption = details, details = details)
}

p_value_label <- function(p, stars = FALSE) {
  if (stars) {
    return(as.character(cut(
      p, breaks = c(-Inf, 0.0001, 0.001, 0.01, SIGNIFICANCE_LEVEL, Inf),
      labels = c("****", "***", "**", "*", "NS"), right = FALSE
    )))
  }
  ifelse(p > 0, paste0("p = ", format.pval(p, digits = 3, eps = 0)),
         paste0("p < ", format(.Machine$double.eps, digits = 3)))
}

server <- function(input, output, session) {
  output$example_table <- renderTable({
    tibble(ID = "S1", Genotype = "WT", Condition = "Ctrl",
           B_Cells = "15.5%", T_Cells = 45.2)
  })

  sheet_names <- reactive({
    req(input$file)
    excel_sheets(input$file$datapath)
  })

  output$sheet_selector <- renderUI({
    selectInput("sheet_select", "2. Select Sheet:", choices = sheet_names())
  })

  raw_df <- reactive({
    req(input$sheet_select %in% sheet_names())
    # Guess from the whole sheet so text later in a column survives import.
    read_excel(input$file$datapath, sheet = input$sheet_select, guess_max = 1048576L) %>%
      filter(if_any(everything(), ~ !is.na(.x)))
  })

  import_profile <- reactive({
    df <- raw_df()
    candidates <- df[!is_identifier_column(names(df))]
    candidates <- candidates[vapply(candidates, function(x) is.numeric(x) || is.character(x), logical(1))]
    parsed <- lapply(candidates, parse_measurement)
    present <- lapply(candidates, function(x) {
      if (is.character(x)) !is.na(x) & nzchar(str_trim(x)) else !is.na(x)
    })
    usable <- names(parsed)[vapply(names(parsed), function(column) {
      n_present <- sum(present[[column]])
      n_present > 0L && sum(!is.na(parsed[[column]])) >= 0.8 * n_present
    }, logical(1))]
    failures <- vapply(usable, function(column) {
      sum(present[[column]] & is.na(parsed[[column]]))
    }, integer(1))
    list(values = tibble::as_tibble(parsed[usable], .rows = nrow(df)), failures = failures)
  })

  grouping_choices <- reactive({
    df <- raw_df()
    text_columns <- names(df)[vapply(df, is.character, logical(1))]
    setdiff(text_columns, names(import_profile()$values))
  })

  default_group <- reactive({
    choices <- grouping_choices()
    candidates <- choices[!is_identifier_column(choices)]
    repeated <- vapply(raw_df()[candidates], function(x) {
      x <- x[!is.na(x) & nzchar(str_trim(x))]
      length(x) > 0L && length(unique(x)) / length(x) <= 0.8
    }, logical(1))
    head(c(candidates[repeated], candidates, choices), 1L)
  })

  output$grouping_selector <- renderUI({
    choices <- grouping_choices()
    if (length(choices) == 0L) {
      return(helpText("No text columns are available for grouping. All rows will be plotted together."))
    }
    checkboxGroupInput(
      "group_cols", "Grouping columns (choose one or more):",
      choices = choices, selected = default_group()
    )
  })

  observeEvent(input$reset_grouping, {
    updateCheckboxGroupInput(session, "group_cols", selected = default_group())
  })

  selected_groups <- reactive(intersect(input$group_cols, grouping_choices()))
  row_groups <- reactive(group_labels(raw_df(), selected_groups()))

  plot_data <- reactive({
    values <- import_profile()$values
    has_measurement <- Reduce(
      `|`, lapply(values, function(x) !is.na(x)),
      init = rep(FALSE, nrow(raw_df()))
    )
    list(values = values[has_measurement, , drop = FALSE],
         groups = factor(row_groups()[has_measurement]))
  })

  measurement_choices <- reactive(names(import_profile()$values))

  observeEvent(measurement_choices(), {
    choices <- measurement_choices()
    selected <- intersect(choices, input$selected_vars)
    if (length(selected) == 0L) selected <- head(choices, 1L)
    updateCheckboxGroupInput(session, "selected_vars", choices = choices, selected = selected)
  })

  observeEvent(input$select_all_vars, {
    updateCheckboxGroupInput(session, "selected_vars", selected = measurement_choices())
  })

  observeEvent(input$deselect_all_vars, {
    updateCheckboxGroupInput(session, "selected_vars", selected = character(0))
  })

  selected_variables <- reactive(intersect(measurement_choices(), input$selected_vars))

  preview_variable <- reactive({
    selected <- selected_variables()
    if (length(input$preview_var) == 1L && input$preview_var %in% selected) {
      return(input$preview_var)
    }
    head(selected, 1L)
  })

  observeEvent(selected_variables(), {
    updateSelectInput(
      session, "preview_var",
      choices = selected_variables(), selected = preview_variable()
    )
  })

  output$import_notes <- renderText({
    failures <- import_profile()$failures
    failures <- failures[failures > 0L]
    if (length(failures) == 0L) return(NULL)
    details <- paste0(names(failures), " (", failures, ")", collapse = ", ")
    paste("Values that could not be read as numbers were excluded from plots.", details)
  })

  output$table_preview <- renderTable({
    df <- raw_df()
    group_header <- tail(make.unique(c(names(df), "Group")), 1L)
    head(bind_cols(df, tibble(!!group_header := row_groups())), 10)
  })

  to_gg <- function(tp_obj) {
    if (inherits(tp_obj, "ggplot")) return(tp_obj)
    plot(tp_obj)
  }

  custom_order <- reactiveVal(character())
  unordered_groups <- reactive(levels(plot_data()$groups))
  groups_in_data <- reactive({
    groups <- unordered_groups()
    c(intersect(custom_order(), groups), setdiff(groups, custom_order()))
  })

  output$group_order_controls <- renderUI({
    groups <- groups_in_data()
    if (length(groups) < 2L) return(NULL)

    selected <- intersect(isolate(input$move_group), groups)
    tagList(
      selectInput("move_group", "Group order (left to right)", choices = groups,
                  selected = selected),
      tags$p(paste(groups, collapse = " → ")),
      actionButton("move_left", "Move left", class = "btn-default btn-sm"),
      actionButton("move_right", "Move right", class = "btn-default btn-sm"),
      actionButton("reset_order", "Reset order", class = "btn-default btn-sm")
    )
  })

  move_group <- function(step) {
    groups <- groups_in_data()
    index <- match(input$move_group, groups)
    if (length(index) != 1L || is.na(index)) return()
    target <- index + step
    if (target < 1L || target > length(groups)) return()
    groups[c(index, target)] <- groups[c(target, index)]
    custom_order(groups)
  }

  observeEvent(input$move_left, move_group(-1L))
  observeEvent(input$move_right, move_group(1L))
  observeEvent(input$reset_order, custom_order(character()))
  observeEvent(list(input$file, input$sheet_select, selected_groups()), {
    custom_order(character())
  }, priority = 10)

  default_palette_n <- function(n) {
    anchors <- MY_DEFAULT_COLORS
    if (n <= length(anchors)) return(anchors[seq_len(n)])
    extra <- grDevices::hcl.colors(n - length(anchors), palette = "Dark 3")
    c(anchors, extra)
  }

  default_palette <- reactive({
    groups <- unordered_groups()
    palette <- setNames(default_palette_n(length(groups)), groups)
    palette[groups_in_data()]
  })

  color_input_ids <- reactive({
    vapply(groups_in_data(), function(label) {
      paste0("col_", paste(as.character(charToRaw(enc2utf8(label))), collapse = ""))
    }, character(1))
  })

  output$group_color_pickers <- renderUI({
    if (!isTRUE(input$use_custom_group_colors)) return(NULL)

    palette <- default_palette()
    ids <- color_input_ids()
    tagList(
      tags$b("Custom colors per group"),
      lapply(names(palette), function(label) {
        id <- ids[[label]]
        old_color <- isolate(input[[id]])
        colourInput(
          inputId = id,
          label = label,
          value = if (isTruthy(old_color)) old_color else palette[[label]],
          allowTransparent = FALSE
        )
      })
    )
  })

  group_palette <- reactive({
    palette <- default_palette()
    if (!isTRUE(input$use_custom_group_colors)) return(palette)

    ids <- color_input_ids()
    vapply(names(palette), function(label) {
      selected <- input[[ids[[label]]]]
      if (isTruthy(selected)) selected else palette[[label]]
    }, character(1))
  })

  legend_dims_vertical <- function(groups, text_pt = 11, key_cm = 0.42) {
    # open null device for safe measurement (prevents device errors)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)

    # set font size for measurement
    grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = text_pt)))

    txt_w_in <- max(grid::convertWidth(
      grid::stringWidth(groups),
      unitTo = "in",
      valueOnly = TRUE
    ))

    grid::popViewport()

    txt_w_cm <- txt_w_in * 2.54

    # total width = left pad + key + gap + text + right pad
    w_cm <- 0.8 + key_cm + 0.6 + txt_w_cm + 1.2

    # height per row + padding
    row_h_cm <- 0.60
    h_cm <- 0.8 + row_h_cm * length(groups) + 0.8

    list(w_cm = w_cm, h_cm = h_cm)
  }

  # --- manual vertical legend: square keys + no ggplot legend (so no “extra box”) ---
  legend_plot_vertical <- function(groups, pal_named,
                                   key_cm = 0.42,
                                   text_pt = 8) {
    df_leg <- tibble(
      label = as.character(groups),
      fill  = unname(pal_named[groups]),
      y     = rev(seq_along(groups))
    ) %>%
      mutate(
        x_key  = 0,
        x_text = key_cm/2 + 0.30
      )

    max_chars <- max(nchar(df_leg$label))
    x_right <- df_leg$x_text[1] + max_chars * 0.18  # a bit more generous than 0.14

    ggplot(df_leg, aes(y = y)) +
      geom_tile(aes(x = x_key, fill = fill),
                width = key_cm, height = key_cm, color = "black") +
      geom_text(aes(x = x_text, label = label),
                hjust = 0, vjust = 0.5, color = "black", size = text_pt / ggplot2::.pt) +
      scale_fill_identity() +
      scale_x_continuous(
        limits = c(-key_cm, x_right),
        expand = expansion(mult = c(0, 0))
      ) +
      coord_cartesian(clip = "off") +        # <-- IMPORTANT
      theme_void() +
      theme(
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        text = element_text(size = as.numeric(text_pt)),
        plot.margin = margin(t = 8, r = 120, b = 8, l = 8, unit = "pt")  # <-- more right room
      )
  }

  statistics_for <- function(variable) {
    data <- plot_data()
    groups <- factor(data$groups, levels = groups_in_data())
    method <- if (is.null(input$stat_test)) "auto" else input$stat_test
    run_comparisons(groups, data$values[[variable]], method)
  }

  preview_statistics <- reactive({
    variable <- preview_variable()
    req(length(variable) > 0L)
    statistics_for(variable)
  })

  output$stat_details <- renderText(preview_statistics()$details)
  output$stat_table <- renderTable({
    pairs <- preview_statistics()$pairs
    req(nrow(pairs) > 0L)
    transmute(pairs, Group = left, Comparison = right,
              `P value` = ifelse(is.finite(p), format.pval(p, digits = 6), "Unavailable"))
  })

  add_comparison_brackets <- function(plot, pairs, groups, values) {
    if (nrow(pairs) == 0L) return(plot)

    top <- max(values, na.rm = TRUE)
    step <- if (top > 0) 0.15 * top else 1
    brackets <- pairs %>%
      mutate(x = match(left, groups), xend = match(right, groups)) %>%
      arrange(xend - x, x) %>%
      mutate(y = top + row_number() * step,
             label = p_value_label(p, stars = identical(input$p_labels, "stars")))
    tips <- bind_rows(select(brackets, x, y), transmute(brackets, x = xend, y))

    plot +
      geom_segment(data = brackets, aes(x = x, xend = xend, y = y, yend = y),
                   inherit.aes = FALSE, linewidth = 0.3) +
      geom_segment(data = tips, aes(x = x, xend = x, y = y, yend = y - 0.22 * step),
                   inherit.aes = FALSE, linewidth = 0.3) +
      geom_text(data = brackets, aes(x = (x + xend) / 2, y = y + 0.15 * step, label = label),
                inherit.aes = FALSE, vjust = 0, size = 8 / ggplot2::.pt)
  }

  plot_width_cm <- reactive(length(groups_in_data()) * input$bar_width + 4)

  plot_height_cm <- function(plot) {
    title_lines <- str_count(plot$labels$title, "\n")
    caption_lines <- str_count(plot$labels$caption, "\n")
    input$plot_height + 3 + 0.48 * title_lines + 0.33 * caption_lines
  }

  plot_generator <- function(var_name, force_no_legend = FALSE) {
    data <- plot_data()
    pal_named <- group_palette()
    fixed_width <- length(pal_named) * input$bar_width
    groups <- groups_in_data()
    df <- tibble(Group = factor(data$groups, levels = groups), valor = data$values[[var_name]])
    tests <- statistics_for(var_name)
    pairs <- filter(tests$pairs, is.finite(p))
    if (!identical(input$p_visibility, "all")) pairs <- filter(pairs, p < SIGNIFICANCE_LEVEL)
    axis_breaks <- waiver()
    if (nrow(pairs) > 0L) {
      # Leave the space above the observed data available for comparison labels.
      top <- max(df$valor, na.rm = TRUE)
      ticks <- scales::breaks_extended()(c(0, top))
      axis_breaks <- ticks[ticks >= 0 & ticks <= top]
    }
    text_width <- plot_width_cm() - (2 * PLOT_MARGIN_PT / 72.27) * 2.54 - 0.3
    title <- wrap_plot_text(var_name, text_width, size = 12, face = "bold")
    y_title <- wrap_plot_text(var_name, input$plot_height - 0.3, size = 10)
    caption <- wrap_plot_text(tests$caption, text_width, size = 8)

    p <- df %>%
      tidyplot(x = Group, y = valor, color = Group,
               width = fixed_width, height = input$plot_height, unit = "cm") %>%
      add(stat_summary(fun = mean, geom = "bar", color = "black", width = 0.8, linewidth = 0.3) ) %>%
      add_sem_errorbar(color = "black", linewidth = 0.3) %>%
      add(geom_jitter(position = position_jitter(width = 0.15, height = 0),
                      size = 1.75, color = "black", fill = "white", shape = 21)) %>%
      add(scale_fill_manual(values = pal_named)) %>%
      add(coord_cartesian( clip = "off")) %>%
      adjust_y_axis_title(y_title) %>%
      adjust_x_axis_title("") %>%
      add(labs(title = title, caption = caption)) %>%
      add(theme = theme(
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA) ,
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5, margin = margin(b = 10)),
        plot.title.position = "plot",
        plot.caption = element_text(size = 8, hjust = 0.5, margin = margin(t = 5)),
        plot.caption.position = "plot",
        axis.line = element_line(colour = "black", linewidth = 0.3),
        axis.ticks.y = element_line(linewidth = 0.3),
        axis.text.y = element_text(color = "black", size = 10),
        axis.title.y = element_text(color = "black", size = 10),
        axis.text.x = element_blank(),
        legend.background     = element_rect(fill = "transparent", colour = NA),
        legend.box.background = element_rect(fill = "transparent", colour = NA),
        legend.key            = element_rect(fill = "transparent", colour = NA),

        # IMPORTANT: extra right margin prevents clipping of p-values etc.
        plot.margin = margin(t = 10, r = PLOT_MARGIN_PT, b = 10, l = PLOT_MARGIN_PT, unit = "pt"),

        # The combined PDF uses a shared legend.
        legend.position = if (force_no_legend) "none" else if (isTRUE(input$show_legend)) "right" else "none"
      ))

    p <- p %>%
      add_reference_lines(y = 0, linetype = "solid", linewidth = 0.3) %>%
      add(scale_y_continuous(
        limits = c(0, NA),
        breaks = axis_breaks,
        guide  = "prism_offset_minor",
        expand = expansion(mult = c(0, 0.075))
      )) %>%
      add(theme = theme(
        panel.background = element_rect(fill = "transparent", colour = NA),
        plot.background = element_rect(fill = "transparent", colour = NA),
        axis.line.y = element_line(colour = "black", linewidth = 0.3),
        axis.line.x = element_blank(),
        axis.ticks.x = element_blank()
      ))

    add_comparison_brackets(p, pairs, groups, df$valor)
  }

  output$big_plot <- renderPlot({
    validate(need(length(measurement_choices()) > 0L, "This sheet has no numeric measurement columns."))
    variable <- preview_variable()
    validate(need(length(variable) > 0L, "Select a measurement to preview."))
    print(plot_generator(variable))
  }, res = 300)

  export_prefix <- reactive({
    req(input$file$name, input$sheet_select)
    workbook <- tools::file_path_sans_ext(basename(input$file$name))
    parts <- substr(filename_stem(c(workbook, input$sheet_select)), 1L, 48L)
    paste(parts, collapse = "_")
  })

  output$download_combined_pdf <- downloadHandler(
    filename = function() paste0(export_prefix(), "_PDF.zip"),
    content = function(file) {
      variables <- selected_variables()
      req(length(variables) > 0L)

      tmpdir <- tempfile("pdfpkg_")
      dir.create(tmpdir)
      on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

      plot_list <- lapply(variables, function(v) to_gg(plot_generator(v, force_no_legend = TRUE)))
      num_cols <- ceiling(sqrt(length(plot_list)))
      row_index <- ceiling(seq_along(plot_list) / num_cols)
      row_heights <- tapply(vapply(plot_list, plot_height_cm, numeric(1)), row_index, max)
      grid_plots <- plot_grid(plotlist = plot_list, ncol = num_cols, align = "hv",
                              axis = "tblr", rel_heights = unname(row_heights))

      groups <- groups_in_data()
      pal_named <- group_palette()
      dims <- legend_dims_vertical(groups, text_pt = 11, key_cm = 0.42)
      leg_plot <- legend_plot_vertical(groups, pal_named, key_cm = 0.42, text_pt = 11)
      final_pdf <- plot_grid(
        leg_plot, grid_plots, ncol = 1,
        rel_heights = c(dims$h_cm, sum(row_heights))
      )

      combined_path <- file.path(tmpdir, paste0(export_prefix(), "_Combined.pdf"))
      ggsave(
        combined_path, final_pdf,
        width  = max(num_cols * plot_width_cm() + 2, dims$w_cm),
        height = sum(row_heights) + dims$h_cm,
        units = "cm", limitsize = FALSE, device = cairo_pdf, bg = "transparent"
      )

      legend_pdf_path <- file.path(tmpdir, paste0(export_prefix(), "_Legend.pdf"))
      ggsave(
        legend_pdf_path, leg_plot,
        width = dims$w_cm, height = dims$h_cm, units = "cm",
        bg = "transparent", device = cairo_pdf, limitsize = FALSE
      )

      zip::zipr(zipfile = file, files = c(combined_path, legend_pdf_path))
    }
  )

  output$download_all_png <- downloadHandler(
    filename = function() paste0(export_prefix(), "_PNG.zip"),
    content = function(file) {
      variables <- selected_variables()
      req(length(variables) > 0L)

      tmpdir <- tempfile("pngs_")
      dir.create(tmpdir)
      on.exit(unlink(tmpdir, recursive = TRUE), add = TRUE)

      w_cm <- plot_width_cm() + if (isTRUE(input$show_legend)) 3 else 0
      paths <- file.path(tmpdir, paste0(export_prefix(), "_", png_filenames(variables)))
      for (i in seq_along(variables)) {
        p <- to_gg(plot_generator(variables[[i]]))
        ggsave(paths[[i]], plot = p, width = w_cm, height = plot_height_cm(p),
               units = "cm", dpi = 600, bg = "transparent")
      }

      groups <- groups_in_data()
      pal_named <- group_palette()

      lp <- legend_plot_vertical(groups, pal_named, key_cm = 0.42, text_pt = 11)
      dims <- legend_dims_vertical(groups)

      legend_png_path <- file.path(tmpdir, paste0(export_prefix(), "_Legend.png"))

      ggsave(
        legend_png_path, lp,
        width = dims$w_cm, height = dims$h_cm, units = "cm",
        dpi = 600, bg = "transparent", limitsize = FALSE
      )

      zip::zipr(zipfile = file, files = c(paths, legend_png_path))
    }
  )
}

shinyApp(ui = ui, server = server)
