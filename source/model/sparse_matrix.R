##############################
# SparseMatrix fun operators #
##############################

sun = function(X){
  return(unique(as.vector(as.matrix(X))))
}

sinv = function(X){
  tmp <- Matrix::which(X != 0)
  X[tmp] <- 1/X[tmp]
  return(X)
}

sintersection = function(X,Y, names = dimnames(X), dims = dim(X)) {#
  sX <- Matrix::summary(X)
  sY <- Matrix::summary(Y)
  sRes <- merge(sX, sY, by=c("i", "j"))
  Matrix::sparseMatrix(i=sRes[,1], j=sRes[,2], x=sRes[,3],
               dimnames=names, dims = dims)
}

sthresh = function(X, thresh){
  if(any(sun(X)< thresh & sun(X) != 0)){
    print(paste('Warning: deleted values under', thresh, sep = " "))
    print(sun(X)[sun(X)< thresh & sun(X) != 0])
    print(paste("Lost", sum(X[X<thresh]),sep = " "))
    return(Matrix::drop0(X, tol = thresh))
  }
  else{
    return(X)
  }
}
