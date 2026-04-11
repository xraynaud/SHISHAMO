Reduce("+",
       lapply(
         marks(X[marks(X)$sp %in% (bind_rows(lapply(1:parms$biology$nSp, function(s) cbind(s=s, as.data.frame(which(parms$biology$spmatrixes[[s]]!=0, arr.ind = T))))) %>% filter(row == r) %>% pull(s))]),
         function(i) disk_list[[i$sp]])
       )


  