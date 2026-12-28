
library(dplyr)
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
simulate <- "--simulate" %in% args
folder <- Sys.getenv("BSM_DIR", "BSM_1000")
out <- Sys.getenv("BSM_OUT", file.path(folder, "figures_02"))
model <- Sys.getenv("BSM_MODEL", "Citrus_DEC+J_M0_unconstrained_v1.Rdata")
map_file <- Sys.getenv("BSM_MAP", "tdwg_POWO_phylorealm_sf_new.rds")
cache <- file.path(folder, "DEC_J_BSM_output.rds")
if (simulate && length(list.files(folder, all.files=TRUE, no..=TRUE)))
  stop("Choose an empty BSM_DIR for a new simulation.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_fit <- function() {
    env <- new.env()
    if (!"res" %in% load(model, envir=env)) stop("DEC+J file must contain res.")
    env$res
}

# 1. Generate or reload the original stochastic maps.
if (simulate) {
    res <- read_fit()
    BSM_output <- BioGeoBEARS::runBSM(res=res,
      stochastic_mapping_inputs_list=BioGeoBEARS::get_inputs_for_stochastic_mapping(res=res),
      maxnum_maps_to_try=2000, nummaps_goal=1000, maxtries_per_branch=40000,
      save_after_every_try=TRUE, savedir=paste0(folder,"/"), seedval=12345)
} else if (!"--rds" %in% args && all(file.exists(file.path(folder, c(
  "RES_ana_events_tables.Rdata","RES_clado_events_tables.Rdata"))))) {
  message("Reading paired original event tables in ", folder)
  BSM_output <- new.env()
  for (kind in c("ana","clado")) {
    key <- paste0("RES_",kind,"_events_tables")
    stopifnot(key %in% load(file.path(folder,paste0(key,".Rdata")),envir=BSM_output))
  }
} else {
  message("Reading ", cache)
  if (!file.exists(cache)) stop("Missing saved maps: ", cache)
  BSM_output <- readRDS(cache)
}
RES_ana_events_tables <- BSM_output$RES_ana_events_tables
RES_clado_events_tables <- BSM_output$RES_clado_events_tables
for (tables in list(RES_ana_events_tables, RES_clado_events_tables))
  stopifnot(length(tables)==1000L, all(vapply(tables,is.data.frame,logical(1))))
if (simulate) saveRDS(BSM_output, cache)

save_plot <- function(p, name, width, height) {
  for (ext in c("pdf","png"))
    ggsave(file.path(out,paste0(name,".",ext)), plot=p,
           width=width,height=height,units="mm",dpi=600,bg="white",
           device=if (ext=="pdf") grDevices::cairo_pdf else "png")
}

# 2. Assign ambiguous dispersal sources once per event.
if (!"--counts-only" %in% args) {
  DEC_J_fit <- read_fit()
  inputs <- DEC_J_fit$inputs
  mats <- BioGeoBEARS::get_Qmat_COOmat_from_BioGeoBEARS_run_object(
    BioGeoBEARS_run_object=inputs, include_null_range=inputs$include_null_range)
  stopifnot(setequal(mats$areanames, LETTERS[1:9]))
  set.seed(12345)
  assigned <- BioGeoBEARS::simulate_source_areas_ana_clado(
    res=DEC_J_fit, clado_events_tables=RES_clado_events_tables,
    ana_events_tables=RES_ana_events_tables, areanames=mats$areanames)
  ana <- assigned$ana_events_tables
  clado <- assigned$clado_events_tables
stopifnot(length(ana) == 1000, length(clado) == 1000)
events <- bind_rows(
  bind_rows(ana, .id = "map") |>
    filter(event_type == "d") |>
    transmute(map, source = as.character(ana_dispersal_from),
      target = as.character(dispersal_to), age = abs_event_time),
  bind_rows(clado, .id = "map") |>
    filter(clado_event_type == "founder (j)",
      clado_dispersal_to %in% LETTERS[1:9]) |>
    transmute(map, source = as.character(clado_dispersal_from),
      target = as.character(clado_dispersal_to), age = time_bp)
)
stopifnot(all(is.finite(events$age)), all(events$age >= 0),
  all(events$source %in% LETTERS[1:9]), all(events$target %in% LETTERS[1:9]),
  all(events$source != events$target))
routes <- events |>
  group_by(source, target) |>
  summarise(count = dplyr::n(), maps = n_distinct(map), median_ma = median(age),
    lower_ma = quantile(age, .025), upper_ma = quantile(age, .975), .groups = "drop") |>
  mutate(weight = count / sum(count))
threshold <- quantile(routes$weight, .7)
shown <- filter(routes, weight > threshold)

routes <- routes |> mutate(shown = weight > threshold) |> arrange(desc(count))
write.csv(routes, file.path(out,"Table_S18_dispersal_routes.csv"), row.names=FALSE)
print(c(events=sum(routes$count), routes=nrow(routes), shown=nrow(shown)))
archive <- Sys.getenv("BSM_ROUTES")
if (nzchar(archive)) {
    prior <- read.csv(archive)
    stopifnot(all(names(routes) %in% names(prior)),
      !anyDuplicated(prior[c("source","target")]),
      isTRUE(all.equal(prior$weight, prior$count/sum(prior$count))))
    comparison <- full_join(routes, prior, by=c("source","target"),
                            suffix=c("_new","_archived"))
    write.csv(comparison,file.path(out,"route_comparison.csv"),row.names=FALSE)
    message("Archived routes: ",nrow(prior),", events: ",sum(prior$count))
}
if (!file.exists(map_file)) {
    warning("Set BSM_MAP to the polygon RDS to draw Fig. 5.")
} else {
  library(sf)
  realm_names <- c("Palearctic","China_Tropical","Indo-Malesian","Australasia",
    "African","Saharo-Arabian","Nearctic","Neotropical","Pacific_Is")
  map <- readRDS(map_file) |>
    st_transform(4326) |>
    mutate(area = LETTERS[match(PhyloRealm_final, realm_names)])
  old_s2 <- sf_use_s2(FALSE)
  shapes <- map |> filter(!is.na(area)) |> st_make_valid() |>
    group_by(area) |> summarise()
  xy <- st_coordinates(suppressWarnings(st_centroid(st_geometry(shapes))))
  sf_use_s2(old_s2)
  centres <- data.frame(area = shapes$area, x = xy[,1], y = xy[,2])
  # Use Hawaii as the representative Pacific Islands anchor.
  centres[centres$area == "I", c("x", "y")] <- list(-155.5, 19.6)
  draw_map <- function(shown, filename) {
    arrows <- shown |>
      left_join(centres, by = c("source" = "area")) |>
      left_join(centres, by = c("target" = "area"), suffix = c("_start","_end"))
    stopifnot(all(complete.cases(arrows)))
    paths <- bind_rows(lapply(seq_len(nrow(arrows)), function(i) {
        a <- arrows[i, ]
        t <- seq(0, 1, length.out = 81)
        dx <- a$x_end - a$x_start
        dy <- a$y_end - a$y_start
        data.frame(id = i, source = a$source, weight = a$weight,
          x = a$x_start + t * dx - .5 * t * (1-t) * dy,
          y = a$y_start + t * dy + .5 * t * (1-t) * dx)
    }))
    palette <- setNames(c("#62AAA2","#873F79","#615C94","#B94D42","#4685AC",
      "#BA6D2C","#638633","#B86082","#767676"), LETTERS[1:9])
    realm_labels <- c("Palearctic","South-Central China","Indomalaya","Australasia",
      "Afrotropics","Saharo-Arabian","Nearctic","Neotropics","Pacific islands")
    centres$label_y <- centres$y - ifelse(centres$area %in% c("C","F"), 12, ifelse(centres$area == "I", 2.5, 4))
    p <- ggplot() +
      geom_sf(data = map, aes(fill = area), colour = NA, alpha = .47) +
      geom_path(data = paths, aes(x,y,group=id,colour=source,linewidth=weight),
        lineend = "round", arrow = grid::arrow(length=grid::unit(2.8,"mm"),type="closed"),
        arrow.fill = NULL) +
      geom_label(data = centres, aes(x,label_y,label=area), size=3, fontface="bold",
        linewidth=0, label.padding=grid::unit(.11,"lines"), fill="#FFFFFFCA") +
      scale_colour_manual(values=palette,guide="none") +
      scale_fill_manual(values=palette, na.value="grey94", breaks=names(palette),
        labels=paste(names(palette), realm_labels), name="Biogeographic regions") +
      scale_linewidth_continuous(range=c(.85,2.8), name="Share of pooled events",
        breaks=c(.01,.04,.08,.12,.16), labels=scales::label_percent(accuracy=1)) +
      coord_sf(xlim=c(-180,180), ylim=c(-60,86), expand=FALSE) +

      theme_void(base_size=11) +
      theme(legend.position="right", plot.background=element_rect(fill="white", colour=NA),
        plot.margin=margin(12,12,12,12), plot.subtitle=element_text(margin=margin(b=9)))

    save_plot(p,filename,260,135)
  }
  draw_map(shown,"Fig5_dispersal_routes")
  if (nzchar(archive)) draw_map(filter(prior,shown),"Fig5_archived_routes")
}
}

# 3. Count events separately in each map, including zero-count bins.
# Intervals are (a,b], with zero included in the first bin.
breaks <- 0:80
stopifnot(length(RES_ana_events_tables)==1000L, length(RES_clado_events_tables)==1000L)
summarize_events <- function(maps, age_col, type_col, event, label, panel) {
  counts <- vapply(maps, function(tbl) {
    stopifnot(is.data.frame(tbl), all(c(age_col, type_col) %in% names(tbl)))
    age <- tbl[[age_col]][which(tbl[[type_col]] == event)]
    stopifnot(all(is.finite(age)), all(age >= 0 & age <= max(breaks)))
    hist(age, breaks, include.lowest=TRUE, right=TRUE, plot=FALSE)$counts
  }, integer(length(breaks)-1))
  ci <- t(apply(counts, 1, quantile, probs=c(.025,.975), names=FALSE))
  data.frame(panel, event=label, bin_start=head(breaks,-1), bin_end=tail(breaks,-1),
    midpoint=head(breaks,-1)+.5, mean=rowMeans(counts), lower=ci[,1], upper=ci[,2])
}
ana <- function(event,label) summarize_events(RES_ana_events_tables,"abs_event_time","event_type",
  event,label,"(a) Anagenetic events")
clado <- function(event,label) summarize_events(RES_clado_events_tables,"time_bp","clado_event_type",
  event,label,"(b) Cladogenetic events")
d <- ana("d","Range expansion")
e <- ana("e","Local extinction")
y <- clado("sympatry (y)","Within-area cladogenesis")
s <- clado("subset (s)","Subset sympatry")
v <- clado("vicariance (v)","Vicariance")
j <- clado("founder (j)","Founder event")
event_summary <- rbind(d,e,y,s,v,j)
plot_data <- event_summary[event_summary$event %in% unique(event_summary$event[event_summary$mean>0]),]
pal <- c("Range expansion"="#00836E","Local extinction"="#595959",
         "Within-area cladogenesis"="#2867A3","Subset sympatry"="#9A5496",
         "Vicariance"="#C76B09","Founder event"="#B43C4D")
p <- ggplot(plot_data,aes(midpoint,mean,colour=event,fill=event)) +
  geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.15,colour=NA) +
  geom_line(linewidth=.65) +
  facet_wrap(~panel,ncol=1,scales="free_y",strip.position="top") +
  scale_x_reverse(limits=c(80,0),breaks=seq(80,0,-10),expand=expansion(mult=0)) +
  scale_y_continuous(expand=expansion(mult=c(0,.08))) +
  scale_colour_manual(values=pal,breaks=names(pal),name=NULL) +
  scale_fill_manual(values=pal,breaks=names(pal),guide="none") +
  labs(x="Time before present (Ma)",y="Mean event count per 1-Myr bin") +
  theme_classic(base_size=10) +
  theme(legend.position="bottom",strip.background=element_blank(),strip.placement="outside",
        strip.text=element_text(hjust=0,face="bold"),panel.spacing=grid::unit(9,"pt"),
        plot.margin=margin(8,12,8,8)) +
  guides(colour=guide_legend(nrow=2,byrow=TRUE))

write.csv(event_summary,file.path(out,"Fig6_event_bin_counts.csv"), row.names=FALSE)
save_plot(p,"Fig6_biogeographic_events",183,148)
print(rbind(head(d,2),y[c(which.max(y$mean),1),]))
