G = function(lambda, r) {
  1 - exp(-lambda * pi*r^2 )
}

# Coverage function. V is the surface of discs, not their radii!
coverage_csr = function(lambda,V) {
  lambda = ifelse(is.na(lambda), 0, lambda)
  V = ifelse(is.na(V), 0, V)
    coverage = 1 - exp(-lambda * mean(V))
}

coverage_binomial = function(n, V) {
  r = mean(sqrt(V/pi))
  unlist(lapply(n, function(n_)
  ifelse(r <= 1/2,1-(1-pi*r^2)^(n_),
         ifelse(r <= sqrt(2)/2, 1 - (1 - sqrt(4*r^2-1) + r^2 * (4*acos(1/(2*r)) - pi ))^(n_),
         1))
  ))
}

# 
conc_n=function(n, rate, C0, supply, tend) {
  c(C0 + supply*tend,
    unlist(lapply(1:n,function(x)  
      ifelse(x*rate<=1, ((1-x*rate)^tend) * (C0 - supply/(x*rate)) + supply/(x*rate),supply)
     # ((1-x*rate)^tend) * (C0 - supply/(x*rate)) + supply/(x*rate)
    ))
  )
}

conc_steady = function(n,rate, supply) {
  c(Inf,supply/ifelse((1:n)*rate<=1,(1:n)*rate, 1))
}

coverage_n = function(n, lambda, V) {
  c(dpois(0:(n-1),lambda*V),
#  c(unlist(
#    lapply(0:(n-1),function(x)
#           ((lambda*V)^x)/factorial(x)*exp(-lambda*V))
#  ),
  1-sum(dpois(0:(n-1),lambda*V))
  )
}

# Coverage function. V is the surface of discs, not their radii!
coverage_multi = function(n, lambda,R) {
  ic = list()
  cov = list()
  ic[[1]] = 1
  for (i in 1:n) {
    cov[[i]]=coverage(ic[[i]]*lambda, pi*R^2)
    if (i < n) {
      ic[[i+1]] = coverage(ic[[i]]*lambda, pi*(R+R)^2)
    }
  }
  return(cov)
}

coverage_area = function(process, torus = F, separate = F) {
  process.orig = process
  W = as.owin(process)
  if (torus) {
    process = superimpose(process,
                          shift(process,c(diff(W$xrange),0)),
                          shift(process,c(-diff(W$xrange),0)),
                          shift(process,c(0,diff(W$yrange))),
                          shift(process,c(0,-diff(W$yrange))),
                          shift(process,c(diff(W$xrange),diff(W$yrange))),
                          shift(process,c(-diff(W$xrange),diff(W$yrange))),
                          shift(process,c(diff(W$xrange),-diff(W$yrange))),
                          shift(process,c(-diff(W$xrange),-diff(W$yrange))))
#    process = process[owin(c(-2*ifelse(length(marks(process)$R)>0, max(marks(process)$R), 0),diff(W$xrange)+ifelse(length(marks(process)$R)>0, max(marks(process)$R), 0),c(-ifelse(length(marks(process)$R)>0, max(marks(process)$R), 0),diff(W$yrange)+2*max(marks(process)$R)))]
  }
  return(
    discs(process,radii=marks(process)$R)[W]
  )
}

periodic_boundary = function(process) {
  process.orig = process
  add = max(marks(process)$R)
  W = as.owin(process)
  process = superimpose(process,
                          shift(process,c(diff(W$xrange),0)),
                          shift(process,c(-diff(W$xrange),0)),
                          shift(process,c(0,diff(W$yrange))),
                          shift(process,c(0,-diff(W$yrange))),
                          shift(process,c(diff(W$xrange),diff(W$yrange))),
                          shift(process,c(-diff(W$xrange),diff(W$yrange))),
                          shift(process,c(diff(W$xrange),-diff(W$yrange))),
                          shift(process,c(-diff(W$xrange),-diff(W$yrange))))
 
  return(process[owin(W$xrange + c(-add,add),W$yrange + c(-add,add))]) # This should 
  }
  
