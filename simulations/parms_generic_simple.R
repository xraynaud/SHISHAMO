# Definion for model simulations
# List that will host all parameters
parms = list()
parms$arena = list()
parms$resources = list()
parms$biology = list()

#nRes = 3
#nSp = 3
if (nRes != nSp & nRes-1 != nSp) {
  stop('this script is for cases where nSp == nRes or nSp == nRes-1')
}

circular = (nRes == nSp)
parms$prefix = paste0(nRes,'ressources_',ifelse(circular,'circular','linear'))
print(parms$prefix)


# Time settings
#if (nSp == nRes) {
  parms$nb_iterations = 10
#} else {
#  parms$nb_iterations = 1
#}
parms$save_step = 1 #intervals to register dispo_res_all and prod_res_all

parms$save_list = seq(from = 1, to = parms$nb_iterations,  by = parms$save_step)

if (parms$save_list[[length(parms$save_list)]] != parms$nb_iterations) {
    parms$save_list = c(parms$save_list, parms$nb_iterations)
} #if last step not included in list, adds it: first and last steps always saved

# Warning, parms$save_res = T does not work atm
parms$save_res = F #T = save resource each time step / F = save last step only


### Simulation settings

# Arena definition: (W)indow size and resolution (eps)
parms$height = 1000
parms$width = 1000
parms$arena$W = spatstat.geom::owin(c(0,parms$height),c(0,parms$width))
parms$arena$eps = c(1,1)
parms$arena$torus = F #the disks are repeated to make a periodic edge-correction

# Resource parameters
parms$resources$nRes = nRes # number of resources
parms$resources$amount = c(1000000, rep(0, nRes -1))
parms$resources$homogeneous = rep(T,nRes)
parms$resources$rRes=sqrt(parms$resources$amount/pi) # diameter of resource patches
parms$resources$pRes = c(0.5,rep(0, nRes -1)) # probabililty of resource patches

parms$resources$thresh = 1e-15

# Biology parameters
parms$biology$nSp = nSp# number of species (min 2): new variables must be as long as nSp

parms$biology$N = rep(30,nSp) # min number of cell per species (as list)
parms$biology$Nmax = rep(200,nSp) #max number of cell per species (as list)

parms$biology$R = rep(20,nSp) # radius of species discs (as list)
parms$biology$zone_size_distrib = rep("fixed", nSp)
parms$biology$sR = rep(2,nSp)
parms$biology$distribution_model = rep("csr",nSp)
parms$biology$mu = log(parms$biology$N*10  / spatstat.geom::area.owin(parms$arena$W ))
parms$biology$var= rep(2,nSp)
parms$biology$scale = rep(50,nSp)


# Metabolic relations
######new
#each species needs to have its own matrix
#row = use, col = product


#initialization
parms$biology$matrixes = rep(list(matrix(0, parms$resources$nRes, parms$resources$nRes)) , times = parms$biology$nSp)

for (i in 1:(nSp-1)) {
 # for (j in 1: nRes) {
    parms$biology$matrixes[[i]][i,i+1] = 1 #S1 converts 1 to 2
    
#}
}

if (circular) {
  parms$biology$matrixes[[nSp]][nRes,1] = 1
} else {
  parms$biology$matrixes[[nSp]][nSp, nRes] = 1
}



#adjacency matrix to plot graph
parms$biology$adjacency = Reduce("+", parms$biology$matrixes)


##conversion to sparse matrix
parms$biology$spmatrixes = lapply(1:parms$biology$nSp, function(i) as(parms$biology$matrixes[[i]], "dgCMatrix"))



