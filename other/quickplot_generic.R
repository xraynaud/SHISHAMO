# Fully generic code to reorganise the simulated data into a unique tibble. Can read several results files at once. 
# The code works for a variable number of species and resources (number is read from the result files)

library(tidyverse)
library(spatstat)
library(patchwork)

source("source/other/stochastic_geometry.R")
source("source/other/theoretical_concentration_models.R")

# This is to specify the model to use to calculate theoretical concentrations. 
theoretical_concentration_model = singlecycle_model

files = c("R10.R", "R20.R")#, "R30.R")#,

files = expand.grid(c("outs/3ressources_circular_"), files)#work/5ressources_circular/5ressources_circular_"), files)
files = paste0(files$Var1, files$Var2)

results = list()
for (f in rev(seq_along(files))) {
  load(files[f])
  results[[f]] = bind_rows(
    lapply(outs, function(x) {
      bind_cols(
        # The three following lines read the parameter values from the result object to populate columns that contains the number of cell per species, their radius, and the coverage under a boolean model. 
        bind_rows(lapply(1:x$parms$biology$nSp, function(y) tibble(sp = y, value = x$X[marks(x$X)$sp==y]$n))) %>% pivot_wider(names_from = sp, names_prefix = "n",  values_from = value),
        bind_rows(lapply(1:x$parms$biology$nSp, function(y) tibble(sp = y, value = x$parms$biology$R[y]))) %>% pivot_wider(names_from = sp, names_prefix = "r",  values_from = value), 
        bind_rows(lapply(1:x$parms$biology$nSp, function(y) tibble(sp = y, value = coverage_csr(x$X[marks(x$X)$sp==y]$n,(pi*(x$parms$biology$R[y]/1000)^2))))) %>% pivot_wider(names_from = sp, names_prefix = "c",  values_from = value), 
        # other info from the params parameters object
        distrib = x$parms$biology$distribution_model[2], 
        distribRes =  x$parms$resources$homogeneous[1], 
        rRes = x$parms$resources$rRes,
        Resource_start = sum(x$parms$resources$amount),
        # the following line calculates the total amount of each resources at the end of simulations
        bind_rows(lapply(1:x$parms$resources$nRes, function(y) tibble(r = y, value = sum(x$Res[[y]])))) %>% pivot_wider( names_from = r, names_glue = "R{r}_value", values_from = value))
    })
  ) %>% mutate(total = rowSums(across(contains("_value")))) %>%
    # The 3 following lines are to calculate the theoretical concentration from the function theoretical_concentration_model (change the function on line 12). 
    rowwise() %>% mutate(theo = Resource_start*theoretical_concentration_model(c_across(starts_with("c")))) %>% 
    unnest_wider(theo, names_sep = "_") %>% 
    rename_with(~gsub("theo_","",.x), starts_with("theo_")) %>% 
    pivot_longer(cols = -c(num_range("n",1:outs[[1]]$parms$biology$nSp),num_range("r",1:outs[[1]]$parms$biology$nSp),num_range("c",1:outs[[1]]$parms$biology$nSp), distrib, distribRes, rRes, total,Resource_start ), names_to = c("resource", ".value"), names_sep = "_")
  
  if (f == 1) {
    nn = 30 # mettre le nombre de points de l'espece 1
    X = bind_rows(lapply(outs, function(x) tibble(n = npoints(x$X[marks(x$X)$sp == 1]), d = x$parms$biology$distribution_model[x$parms$biology$nSp]))) %>% mutate(id = row_number()) %>% group_split(d) %>% lapply(function(t) t$id[which(t$n == nn)[2]])  %>% lapply(function(i) outs[[i]]$X)
  }
  
  rm(outs)
}
results = bind_rows(results) 

g1 = ggplot(results %>% filter(distribRes & total >0 ), aes(x=n1,y=(value)/(pi*r1^2), colour = as.character(r1), shape = as.character(r1), linetype = as.character(r1))) + 
    geom_abline(intercept = 0, slope = 0, linetype = 2)+
  geom_point(alpha = 0.2) +
#     geom_boxplot(aes( group = n1), coef = Inf) + 
  #geom_smooth(linewidth = 0.5, se = T) + 
  geom_line(aes(y = theo/pi/r1^2)) + 
#  scale_y_continuous(name = "Resource quantity", limits = c(0, NA) )+
  scale_x_continuous(name = NULL)+
  scale_shape_discrete(name = "Range") +
  scale_colour_manual("Range", values = c("#D55E00", "#009E73", "#56B4E9")) +
  scale_linetype_manual("Range", values=c("solid", "twodash", "dotted")) +
  
  #scale_colour_brewer(name = NULL, type = "qual", palette = "Dark2") +
  ggh4x::facet_grid2(cols = vars(resource), rows = vars(distrib), scales = "free_y") +
  theme_light()#+ theme(legend.position = c(0.90,0.65), legend.background = element_rect(fill = NULL), axis.text.x = element_blank(),panel.spacing = unit(2.2, "lines"))

print(g1)
