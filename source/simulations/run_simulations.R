#set.seed(100)

source("source/model/header.R")

library(foreach)

is_cluster <- function() {
  cluster_vars <- c("PBS_JOBID", "SLURM_JOB_ID", "LSB_JOBID", "SGE_TASK_ID")
  any(sapply(cluster_vars, function(var) Sys.getenv(var) != ""))
}

####################
if (is_cluster()) { # we're on a cluster
  #doMPI initialization
  require(doMPI)
  cl <- startMPIcluster()
  registerDoMPI(cl)
} else {  #we're on a local machine assuming it is multicore
  require(doParallel)
  
  cl <- makeCluster(detectCores()-10)
  registerDoParallel(cl)
}
#for (set in 5:5) {
  nRes = 3
  nSp = 2
source("source/simulations/parms_generic_simple.R")

parms.orig = parms
for (R in c(10,20,30)) { #
#set.seed(1234)
  
  parms = parms.orig
  parms$biology$R = rep(R,parms$biology$nSp)
  nsims = 16 #nbr of step between min and max cell number
  replicates = 10 #repetition for a same cell number
  
  distribs = rep(c("csr", "lgcp","lgcp_packed"), each = nsims*replicates)
  dist = c("csr", "lgcp","lgcp_packed")
  
  values = rep(round(seq(parms$biology$N[[1]],parms$biology$Nmax[[1]], length.out=nsims)), length(dist)*replicates)
  for (k in 2:parms$biology$nSp) {
    values = cbind(values,rep(round(seq(parms$biology$N[[k]],parms$biology$Nmax[[k]], length.out=nsims)), length(dist)*replicates))
  }
  values = matrix(values, ncol = parms$biology$nSp)
  
  
  distribs = rep(dist, each = nsims*replicates)
  
  outs = foreach(n = 1:(length(dist)*nsims*replicates)) %dopar% {
    print(paste(n,R,values[n,]))
    parms$biology$N = values[n,]
    if (distribs[n] == "lgcp_packed") {
      parms$biology$distribution_model = c("lgcp",rep("lgcp_packed", times = parms$biology$nSp - 1))
    } else {
      parms$biology$distribution_model = rep(distribs[n], times = parms$biology$nSp)
    }
    system(paste("echo", n, R, values[n,], " >> status"))
    return(simulate(parms))
  }
  
  save(outs, file = paste0("outs/",parms$prefix,"_R",R,".R"))
#}
}
if (is_cluster()) {
  closeCluster(cl)
  mpi.quit()
}
