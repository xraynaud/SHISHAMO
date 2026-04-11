##################################
# Spatial distribution functions #
##################################

# Cells distributions
distribute_cells = function(parms) {
  Xlist = list()
  for (sp in 1:parms$biology$nSp) {
    if (parms$biology$zone_size_distrib[sp]=="normal") {
      R = rnorm(parms$biology$N[sp], mean = parms$biology$R[sp], sd = parms$biology$sR[sp])
    } else {
      R = rep(parms$biology$R[sp],parms$biology$N[sp])
    }
    switch(parms$biology$distribution_model[sp],
           "csr" = {
             newW = spatstat.geom::owin(parms$arena$W$xrange ,parms$arena$W$yrange)
             retry = 1
             while(retry!=0) {
               if (retry >=100) {
                 stop("Cannot generate CSR distribution after 100 tries, aborting")
               }
               Xlist[[sp]] = spatstat.random::runifpoint(parms$biology$N[sp],win = newW)
               if (Xlist[[sp]][parms$arena$W]$n>= parms$biology$N[sp]) {
                 Xlist[[sp]] = Xlist[[sp]][sample(1:Xlist[[sp]]$n,parms$biology$N[sp])]
                 retry = 0
               } else {
                 retry = retry+1
               }
             }
           },
           "lgcp" = {
             if (is.na(parms$biology$var[sp]) |is.na(parms$biology$scale[sp])) {
               stop("Please provide variance and scale parameters for all lcp distributed species")
             }
             maxR = ifelse(parms$biology$zone_size_distrib[sp] == "normal", 
                           parms$biology$R[sp] + qnorm(1-0.0005)*parms$biology$sR[sp]/sqrt(parms$biology$N[sp]), parms$biology$R[sp])
             newW = spatstat.geom::owin(parms$arena$W$xrange + c(-maxR,maxR),parms$arena$W$yrange + c(-maxR,maxR))
             retry = 1
             while(retry!=0) {
               if (retry >=100) {
                 stop("Cannot generate LGCP distribution after 100 tries, aborting")
               }
               Xlist[[sp]] = spatstat.random::rLGCP("exp", parms$biology$mu[sp], var = parms$biology$var[sp], scale = parms$biology$scale[sp], win = newW, saveLambda = T)
               Lambda = attributes(Xlist[[sp]])$Lambda
               if (Xlist[[sp]][parms$arena$W]$n>= parms$biology$N[sp]) {
                 Xlist[[sp]][parms$arena$W] = Xlist[[sp]][parms$arena$W][sample(1:Xlist[[sp]][parms$arena$W]$n,parms$biology$N[sp])]
                 retry = 0
               } else {
                 retry = retry+1
               }
             }
           },
           "lgcp_packed" = {
             if (!exists("Lambda")) {
               "lgcp_packed species must be preceded by lcp distributed species"
             }
             maxR = ifelse(parms$biology$zone_size_distrib[sp] == "normal", 
                           parms$biology$R[sp] + qnorm(1-0.0005)*parms$biology$sR[sp]/sqrt(parms$biology$N[sp]), parms$biology$R[sp])
             newW = spatstat.geom::owin(parms$arena$W$xrange + c(-maxR,maxR),parms$arena$W$yrange + c(-maxR,maxR))
             retry = 1
             while(retry!=0) {
               if (retry >=100) {
                 stop("Cannot generate LGCP-packed distribution after 100 tries, aborting")
               }
               Xlist[[sp]] = spatstat.random::rpoispp(Lambda)
               if (Xlist[[sp]][parms$arena$W]$n>= parms$biology$N[sp]) {
                 Xlist[[sp]][parms$arena$W] = Xlist[[sp]][parms$arena$W][sample(1:Xlist[[sp]][parms$arena$W]$n,parms$biology$N[sp])]
                 retry = 0
               } else {
                 retry = retry+1
               }
             }
           }
    )
    Xlist[[sp]] = Xlist[[sp]][parms$arena$W]
    spatstat.geom::marks(Xlist[[sp]]) = data.frame(sp=as.factor(rep(sp, parms$biology$N[sp])), R = R, alive = rep(T,parms$biology$N[sp]))
  }
  X = Xlist[[1]]
  for (sp in 2:parms$biology$nSp) {
    X = spatstat.geom::superimpose(X, Xlist[[sp]])
  }
  #  Xd = discs(X[marks(X)$alive],radii = marks(X)$R,separate = T)
  
  spatstat.geom::marks(X)$id = c(1:sum(parms$biology$N)) #add id to centers
  
  return(X)
}

# Resource distributions
distribute_resources= function(parms, normalize =F, type = "im")  {
  
  Res = spatstat.geom::solapply(1:parms$resources$nRes, 
                 function(x) {
                   if (parms$resources$homogeneous[x] |  parms$resources$amount[x]==0) {
                     spatstat.geom::as.im(parms$arena$W, value = parms$resources$amount[x]/(spatstat.geom::area.owin(parms$arena$W)*parms$arena$eps), eps=parms$arena$eps)
                   } else {
                     if (!is.na(parms$resources$amount[x])) {
                       spatstat.geom::as.im(spatstat.geom::discs(spatstat.random::rpoispp(-log(1-parms$resources$pRes[x])/parms$resources$amount[x], win=parms$arena$W),radii=parms$resources$rRes[x],mask=T, eps=parms$arena$eps),na.replace=0)*prod(parms$arena$eps)
                     }}})
  
  if(normalize) {
    Res = spatstat.geom::solapply(1:parms$resources$nRes, function(r) {
      if (!parms$resources$homogeneous[r] & sum(Res[r])>0) {
        parms$resources$pRes[r]*spatstat.geom::area.owin(spatstat.geom::as.owin(Res[[r]]))/prod(parms$arena$eps)*(Res[[r]]/sum(Res[[r]]))
      } else {
        Res[[r]]
      }
    })
  }
  
  if (type =="sparse") {
   Res = lapply(Res, function(i) as(as.matrix(i),"dgCMatrix" ))
  }
  
  return(Res)
}