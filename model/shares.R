# Function to calculate resource sharing for each bacteria of all species per pixel
calculate_shares = function(shares_sp, parms, disk_list) {
  return(
    lapply(
      1:parms$resources$nRes, 
      function(r) lapply(
        1:parms$biology$nSp, 
        function(n) Matrix::rowSums(parms$biology$spmatrixes[[n]])[r] * sinv(Matrix::drop0(Reduce('+',lapply(
          1:parms$biology$nSp, 
          function(m) if (Matrix::rowSums(parms$biology$spmatrixes[[m]])[r]>0) {
            Matrix::rowSums(parms$biology$spmatrixes[[m]])[r] * sintersection(shares_sp[[m]],shares_sp[[n]]) 
          } else {
            as(matrix(0, nrow=parms$height,ncol=parms$width), "dgCMatrix")
            }
          ))))
      )
    )
  )
}


# calculate_shares = function(X, parms, disk_list) {
#   total = lapply(
#     1:parms$resources$nRes, 
#     function(r) {
#       species = bind_rows(lapply(
#         1:parms$biology$nSp, 
#         function(s) cbind(s=s, as.data.frame(which(parms$biology$spmatrixes[[s]]!=0, arr.ind = T))))) 
#       %>% filter(row == r) 
#       %>% mutate(rate = sum(parms$biology$spmatrixes[[s]][r,]))
#       %>% select(s, rate)
#    Reduce("+", unlist(
#      lapply(
#        lapply(
#          1:nrow(species),
#          function(l) data.frame(id = marks(X[marks(X)$sp %in% species$s[l]])$id, rate = species$rate[l])),
#        function(sp) lapply(
#          sp$id, 
#          function(id) sp[sp$id==id,]$rate*disk_list[[id]]))))
#    })
#   
#   return(
#     lapply(1:parms$resources$nRes, function(r) 
#       lapply(1:parms$biology$nSp, function(s) sum(parms$biology$spmatrixes[[s]][r,])*sinv(total[[r]]))
#   ))
# }


