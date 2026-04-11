expand_to_torus = function(X, parms) {
  if(parms$arena$torus) {
  X = superimpose(X,
                  shift(X,c(parms$height,0)),
                  shift(X,c(-parms$height,0)),
                  shift(X,c(0,parms$width)),
                  shift(X,c(0,-parms$width)),
                  shift(X,c(parms$height,parms$width)),
                  shift(X,c(-parms$height,parms$width)),
                  shift(X,c(parms$height,-parms$width)),
                  shift(X,c(-parms$height,-parms$width))
                  )
  }
  return(X)
}

expand_to_torus4 = function(X, parms) {
  if (parms$arena$torus) {
  X = superimpose(X,
                  shift(X,c(parms$height,0)),
                  shift(X,c(-parms$height,0)),
                  shift(X,c(0,parms$width)),
                  shift(X,c(0,-parms$width))
  )
  }
  return(X)
}
