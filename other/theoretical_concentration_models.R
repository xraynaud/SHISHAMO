linear_model = function(coverages) {
  coverages = c(1,coverages,0)
  theo = bind_rows(
    lapply(1:(length(coverages)-1), function(c) 
      tibble(R = c,
             value = prod(coverages[1:c])*(1-coverages[c+1])))) %>% 
    pivot_wider(names_from = R, names_glue = "R{R}_theo",  values_from = value)
  
  return(theo)

  }

singlecycle_model = function(coverages) {
  coverages = c(1,coverages,0)
  theo = bind_rows(
    lapply(1:(length(coverages)-2), function(c) 
      tibble(R = c,
             value = 1/(1-prod(coverages[1:length(coverages)-1])) * prod(coverages[1:c])*(1-coverages[c+1])))
    ) %>% 
    pivot_wider(names_from = R, names_glue = "R{R}_theo",  values_from = value)
  
  return(theo)
}

