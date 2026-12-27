lobe_coords <- tibble::tibble(
  lobe = c("frontal", "parietal", "cingulate", "insula", "occipital", "temporal", "global"),
  x = c(1, 1.5, 1, 1, 2, 1.5, NA),   # horizontal placement
  y = c(1.5, 1.5, 1, 0.5, 1, 0.5, NA),    # vertical placement
  rotation = pi*c(-7/10, -7/10, -1/3, 0, 3/5, -3/5, NA)
)

# Define lobes manually
lobe_map <- list(
  global = c("global"),
  frontal   = c("cdmdfr", "frpole", "lobfr", "mobfr", "paracn", "parsopc", "parsobis", 
                "parstgris", "precn", "rrmdfr", "sufr"),
  parietal  = c("ifpl", "pc", "postcn", "sm", "supl"),
  temporal  = c("bankssts", "ehinal", "fusiform", "iftm", "mdtm", "parahpal", 
                "sutm", "tmpole", "trvtm"),
  occipital = c("cuneus", "lingual", "locc", "pericc"),
  cingulate = c("cdacate", "ihcate", "ptcate", "rracate"),
  insula   = c("insula")
)

# Define adjacency relationships between ROI
connections <- list(
  # Frontal Lobe
  cdmdfr = c("rrmdfr", "parsopc", "precn", "sufr"),
  frpole = c("sufr", "rrmdfr"),
  lobfr = c("mobfr"),
  mobfr = c("lobfr"),
  paracn = c("pc", "sufr"),
  parsopc = c("cdmdfr", "precn", "rrmdfr", "parstgris"),
  parsobis = c("rrmdfr", "frpole", "lobfr", "parstgris"),
  parstgris = c("parsobis", "parsopc", "rrmdfr"),
  precn = c("cdmdfr", "postcn"),
  rrmdfr = c("sufr", "cdmdfr", "frpole", "parsobis", "parstgris", "parsopc"),
  sufr = c("rrmdfr", "cdmdfr", "frpole", "rracate", "paracn", "precn", "ptcate", "cdacate", "mobfr"),
  
  # Parietal Lobe
  ifpl = c("sm", "supl", "mdtm", "locc", "sutm", "bankssts"),
  pc = c("supl", "paracn", "postcn", "cuneus", "pericc", "ihcate", "ptcate"),
  postcn = c("precn", "supl"),
  sm = c("supl", "precn", "sutm"),
  supl = c("ifpl", "pc", "cuneus", "precn", "locc"),
  
  # Temporal Lobe
  bankssts = c("sutm", "mdtm", "ifpl"),
  ehinal = c("tmpole", "parahpal", "fusiform"),
  fusiform = c("ehinal", "locc", "iftm"),
  iftm = c("mdtm", "fusiform", "locc"),
  mdtm = c("bankssts", "sutm", "iftm", "locc", "ifpl"),
  parahpal = c("ehinal", "fusiform", "lingual", "ihcate"),
  sutm = c("tmpole", "mdtm", "bankssts", "trvtm", "ifpl", "sm"),
  tmpole = c("ehinal", "fusiform", "sutm"),
  trvtm = c("sutm", "insula"),
  
  # Occipital Lobe
  cuneus = c("locc", "pericc", "pc", "supl"),
  lingual = c("fusiform", "parahpal", "pericc", "locc", "pc", "ihcate"),
  locc = c("ifpl", "iftm", "fusiform", "mdtm", "lingual", "pericc", "cuneus"),
  pericc = c("lingual", "locc", "cuneus", "pc", "ihcate"),
  
  # Cingulate
  cdacate = c("sufr", "ptcate", "rracate"),
  ihcate = c("ptcate", "parahpal", "pc", "lingual", "pericc", "paracn"),
  ptcate = c("cdacate", "ihcate", "sufr", "paracn"),
  rracate = c("sufr", "cdacate", "mobfr"),
  
  # Insular Cortex
  insula = c("trvtm")
)

# Assign each ROI to a lobe
ROI_lobe <- tibble(
  ROI = unlist(lobe_map),
  lobe = factor(rep(names(lobe_map), times = lengths(lobe_map)), levels = c(#'global',
  lobe_coords$lobe))
) %>%
  arrange(factor(lobe, levels = lobe_coords$lobe), ROI) %>%
  mutate(lobe_idx = as.integer(lobe), 
         lobe_ROI_idx = row_number()) %>%
  group_by(lobe) %>%
  mutate(ROI_idx = row_number()) %>%
  ungroup()

# Add basis matrix to the dataframe
lobe_levels <- lobe_coords$lobe


# Initialize adjacency matrix with zeros
if(T) {
  regions <- sort(unique(c(names(connections), unlist(connections))))
  adj_matrix <- matrix(0, nrow = length(regions), ncol = length(regions), 
                       dimnames = list(regions, regions))
  
  # Populate the adjacency matrix
  for (ROI in regions) {
    for (neighbor in connections[[ROI]]) {
      adj_matrix[ROI, neighbor] <- 1
      adj_matrix[neighbor, ROI] <- 1  # Ensure symmetry
    }
  }
  
  # Convert adjacency matrix to graph
  g <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected", diag = FALSE)
  
  # Create a named vector to map names to indices
  region_lookup <- setNames(ROI_lobe$lobe_ROI_idx, ROI_lobe$ROI)
  
  # Convert adjacency matrix to nb object
  nb <- mat2listw(adj_matrix, style = "B", zero.policy = TRUE)$neighbours
  nb_info <- nb2WB(nb)
  
  # Flatten the connection list into a data frame
  edges <- do.call(rbind, lapply(names(connections), function(ROI) {
    data.frame(from = ROI, to = connections[[ROI]], stringsAsFactors = FALSE)
  })) %>%
    mutate(connection = 1)
  
  # Ensure symmetry by adding reverse edges
  edges_sym <- bind_rows(edges, edges %>% rename(from = to, to = from)) %>%
    distinct()
  
  # Complete all combinations for symmetry
  adj_df <- bind_rows(edges, rename(edges, from = to, to = from)) %>%
    distinct() %>%
    mutate(connection = 1) %>%
    complete(from = unique(c(from, to)), to = unique(c(from, to)), fill = list(connection = 0)) %>%
    mutate(connection = as.factor(connection)) %>%
    left_join(tibble(ROI = unlist(lobe_map), 
                     lobe_from = rep(names(lobe_map), 
                                     lengths(lobe_map))), 
              by = c("from" = "ROI")) %>%
    left_join(tibble(ROI = unlist(lobe_map), 
                     lobe_to = rep(names(lobe_map), lengths(lobe_map))),
              by = c("to" = "ROI")) %>%
    arrange(factor(lobe_from, levels = unique(ROI_lobe$lobe)), from,
            factor(lobe_to, levels = unique(ROI_lobe$lobe)), to)
  
  # Get start and end indices per lobe
  lobe_blocks <- ROI_lobe %>%
    filter(ROI != 'global') %>%
    group_by(lobe) %>%
    summarize(xmin = min(lobe_ROI_idx) - 0.5,
              xmax = max(lobe_ROI_idx) + 0.5,
              ymin = min(lobe_ROI_idx) - 0.5,
              ymax = max(lobe_ROI_idx) + 0.5,
              .groups = "drop")
  
  viridis_palette <- viridis::viridis(n = 6, option = "B")
  lobe_colors <- setNames(viridis_palette, lobe_levels[-7])
  lobe_blocks$fill <- lobe_colors
  
  # Updated layout with per-lobe rotation
  ROI_layout <- ROI_lobe %>%
    left_join(lobe_coords, by = "lobe") %>%
    group_by(lobe) %>%
    mutate(
      rotation = ifelse(is.na(rotation), 0, rotation),
      angle = seq(0, 2 * pi, length.out = n() + 1)[1:n()] + rotation,
      x = x + 0.1 * cos(angle),
      y = y + 0.1 * sin(angle),
      x_lab = x + 0.05 * cos(angle),
      y_lab = y + 0.05 * sin(angle)
    )
  
  # Ensure factor levels for plotting
  ROI_order <- ROI_lobe %>%
    arrange(factor(lobe, levels = lobe_coords$lobe), ROI) %>%
    pull(ROI)
  adj_df$from <- factor(adj_df$from, levels = ROI_order)
  adj_df$to   <- factor(adj_df$to, levels = ROI_order)
  
  # Join lobe info to the graph nodes
  V(g)$lobe <- ROI_lobe$lobe[match(V(g)$name, ROI_lobe$ROI)]
  
  ROI_layout <- ROI_layout[match(V(g)$name, ROI_layout$ROI), ]
  V(g)$x <- ROI_layout$x
  V(g)$y <- ROI_layout$y
  
  g_tbl <- as_tbl_graph(g) %>%
    activate(nodes)
  
  # Add lobe center positions
  lobe_labels <- ROI_lobe %>%
    group_by(lobe) %>%
    summarize(
      x = mean(lobe_ROI_idx), 
      y = mean(lobe_ROI_idx),
      .groups = "drop"
    )
  
  # Adjacency network
  plt <- ggraph(g_tbl, layout = "manual", x = x, y = y) +
    geom_mark_hull(aes(x = x, y = y, group = lobe, fill = lobe, color = lobe), linewidth = 1.3, alpha = 0.7, concavity = 4) +
    geom_edge_link(color = "gray10", linetype = 'solid', linewidth = 1, alpha = 0.3) +
    geom_node_point(color = 'black', size = 4) +
    geom_text(data = ROI_layout, aes(x = x_lab, y = y_lab, label = ROI), color = 'black',
              size = 5, , fontface = "bold", show.legend = FALSE, check_overlap = FALSE) +
    scale_color_brewer(palette = "Set2") +
    scale_fill_brewer(palette = "Set2") +
    theme_void() +
    labs(title = "ROI Adjacency Network Grouped by Lobe")
  
  print(plt)
  
  # Adjacency heatmap
  plt <- ggplot(filter(adj_df, connection==1), aes(x = factor(from, levels = ROI_order),
                                                   y = factor(to, levels = ROI_order),
                                                   fill = connection)) +
    geom_abline(aes(intercept = 0, slope = 1)) +
    geom_rect(data = lobe_blocks,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = lobe),
              inherit.aes = FALSE,
              alpha = 0.7) +
    geom_tile(color = "white") +
    scale_fill_manual(
      values = c(setNames(lobe_blocks$fill, lobe_blocks$lobe), "0" = "white", "1" = "black"),
      breaks = lobe_blocks$lobe,
      name = "Lobe"
    ) +
    coord_fixed() +
    theme_minimal(base_size = 12) +
    labs(title = "ROI Adjacency Heatmap with Lobe Backgrounds", x = "ROI", y = "ROI") +
    theme(
      plot.title = element_text(size = 21, hjust = 0.5, face = "bold"),
      axis.text.x = element_text(size = 15, angle = 90, hjust = 0, vjust = 0.25),
      axis.text.y = element_text(size = 15, angle = 0, hjust = 0, vjust = 0.25),
      legend.title = element_text(size = 21, face = "bold"),
      legend.text = element_text(size = 19)
    ) 
  print(plt)
}


# Subset adjacency matrix
wb_sub <- list()
W_l <- list()
for(lobe in lobe_levels[-7]) {
  sub_ROIs <- ROI_lobe$ROI[ROI_lobe$lobe == lobe]
  W_l[[lobe]] <- adj_matrix[sub_ROIs, sub_ROIs, drop = FALSE]

  # nb from subsetted adjacency matrix
  nb_sub  <- mat2listw(W_l[[lobe]], style = "B", zero.policy = TRUE)$neighbours
  wb_sub[[lobe]]  <- nb2WB(nb_sub)
}
