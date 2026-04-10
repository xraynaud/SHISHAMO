# Definion for model simulations
# List that will host all parameters
parms = list()
parms$arena = list()
parms$resources = list()
parms$biology = list()

# Time settings
parms$nb_iterations = 10
parms$save_step = 1 #intervals to register dispo_res_all and prod_res_all

parms$save_list = seq(from = 1, to = parms$nb_iterations,  by = parms$save_step)

if (parms$save_list[[length(parms$save_list)]] != parms$nb_iterations) {
    parms$save_list = c(parms$save_list, parms$nb_iterations)
} #if last step not included in list, adds it: first and last steps always saved

parms$save_res = F #T = save resource each time step / F = save last step only


### Simulation settings
parms$prefix = '4ressources_circular'

# Arena definition: (W)indow size and resolution (eps)
parms$height = 1000
parms$width = 1000
parms$arena$W = owin(c(0,parms$height),c(0,parms$width))
parms$arena$eps = c(1,1)
parms$arena$torus = F #the disks are repeated to make a periodic edge-correction

# Resource parameters
parms$resources$nRes = 3 # number of resources
parms$resources$amount = c(1000000, 0,0)
parms$resources$homogeneous = c(T,T,T)
parms$resources$rRes=sqrt(parms$resources$amount/pi) # diameter of resource patches
parms$resources$pRes = c(0.5,0, 0) # probabililty of resource patches

parms$resources$thresh = 1e-15

# Biology parameters
parms$biology$nSp = 3# number of species (min 2): new variables must be as long as nSp

parms$biology$N = c(30,30,30) # min number of cell per species (as list)
parms$biology$Nmax = c(300,300,300) #max number of cell per species (as list)

parms$biology$R = c(50,50,50) # radius of species discs (as list)
parms$biology$zone_size_distrib = c("fixed", "fixed", "fixed","fixed")
parms$biology$sR = c(2,2,2)
parms$biology$distribution_model = c("csr","csr","csr","csr")
parms$biology$mu = log(parms$biology$N*10  / area.owin(parms$arena$W ))
parms$biology$var= c(2,2,2)
parms$biology$scale = c(50,50,50)


# Metabolic relations
######new
#each species needs to have its own matrix
#row = use, col = product


#initialization
parms$biology$matrixes = rep(list(matrix(0, parms$resources$nRes, parms$resources$nRes)) , times = parms$biology$nSp)

parms$biology$matrixes[[1]][1,2] = 1 #S1 converts 1 to 2
parms$biology$matrixes[[2]][2,3] = 1 #S2 converts 2 to 3
parms$biology$matrixes[[3]][3,1] = 1 #S2 converts 2 to 3
#parms$biology$matrixes[[4]][4,1] = 1 #S2 converts 2 to 3



#adjacency matrix to plot graph
parms$biology$adjacency = Reduce("+", parms$biology$matrixes)


##conversion to sparse matrix
parms$biology$spmatrixes = lapply(1:parms$biology$nSp, function(i) as(parms$biology$matrixes[[i]], "dgCMatrix"))



