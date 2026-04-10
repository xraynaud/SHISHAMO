get_disk_list = function(X, parms, mask) {
  
  if (parms$arena$torus) {
    X = spatstat.geom::periodify(X)
  }
  #  X = expand_to_torus(X, parms)
  
  disk_ind = spatstat.geom::discs(X,radii = spatstat.geom::marks(X)$R,separate = T)
  
  return(
    lapply(unique(spatstat.geom::marks(X)$id), function(i) as(as.matrix(spatstat.geom::as.mask(spatstat.geom::union.owin(disk_ind[which(spatstat.geom::marks(X)$id == i)]), xy = mask)), "dgCMatrix"))
  )
}