library(spatstat)
library(tidyr)
library(dplyr)
library(tidyverse)
library(Matrix)

simulate=function(parms){
  
  #arena mask to select pixels within borders
  mask = spatstat.geom::as.mask(parms$arena$W, eps = parms$arena$eps)
  
  # Initialize bacterial community, do some precalculations
  # distribution of cells
  X = distribute_cells(parms)
  
  # Calculate disks around species as a single list
  disk_list = get_disk_list(X, parms, mask)
  
  #gather disks by species
  disk_list_sp =lapply(1:parms$biology$nSp, function(i) lapply(spatstat.geom::marks(X[spatstat.geom::marks(X)$sp==i])$id, function(g) disk_list[[g]]))
  
  #surface of each disk
  disk_list_sum = lapply(1:parms$biology$nSp, function(h) sapply(disk_list_sp[[h]], sum))
  
  #sparse matrix of the number of bacteria from a species per pixel (for intraspecific competition)
  shares_sp = lapply(1:parms$biology$nSp, function(n) Reduce('+',disk_list_sp[[n]]))
  
  #resource sharing coefficient for each bacteria of different species per pixel
  shares_im = calculate_shares(shares_sp, parms, disk_list)
  
  #ressources initial distribution
  Res=distribute_resources(parms, normalize = T, type = "sparse")
  
  print(paste("Resources at start :", sum(Reduce("+", Res))))
  
  #variables to save resources states at different timesteps
  avail_res_all = data.frame()
  prod_res_all = data.frame()
  Res_all = spatstat.geom::solist()
  
  for (t in 1:parms$nb_iterations){
    #reset at each time step for saving purposes
    avail_res = as.data.frame(matrix(0, ncol=parms$resources$nRes, nrow=X$n))
    names(avail_res) = c(paste0("R", 1:parms$resources$nRes))
    
    sp_avail=list()
    sp_prod=list()
    
    Res_tmp <- Res
    
    for (n in 1:parms$biology$nSp){ 
      #division element-wise
      res_share = lapply(1:parms$resources$nRes, function(r) Res[[r]] * shares_im[[r]][[n]])
      avail_res_tmp  = lapply(spatstat.geom::marks(X[spatstat.geom::marks(X)$sp==n])$id, function(i) c(i,unlist(lapply(1:parms$resources$nRes,function(r) ifelse(Matrix::rowSums(parms$biology$spmatrixes[[n]])[r]>0, sum(sintersection(res_share[[r]],disk_list[[i]])),0)))))
      
      avail_res_tmp = do.call(rbind.data.frame,avail_res_tmp)
      avail_res[avail_res_tmp[,1],1:parms$resources$nRes] = avail_res_tmp[,1+1:parms$resources$nRes]
      
      sp_avail[[n]]=avail_res[which(spatstat.geom::marks(X)$sp==n),] #separation per species
      
      #resource transformation using a matricial product
      sp_prod[[n]]=as.data.frame(matrix(as.matrix(sp_avail[[n]]) %*% parms$biology$spmatrixes[[n]], ncol=parms$resources$nRes, nrow=parms$biology$N[[n]]))
      names(sp_prod[[n]]) = c(paste0("R", 1: parms$resources$nRes))
      
      #post transformation resource spreading
      res_prodim = lapply(1:parms$resources$nRes, function(r)  Matrix::drop0(Reduce("+",lapply(1:parms$biology$N[[n]], function(i) disk_list_sp[[n]][[i]]*sp_prod[[n]][i,r]/disk_list_sum[[n]][[i]]))))
      
      #resource spatial update
      for (R in which(Matrix::rowSums(parms$biology$spmatrixes[[n]])>0)) {
        Res_tmp[[R]] = Matrix::drop0(Res_tmp[[R]]  - res_share[[R]] * shares_sp[[n]] )
      } 
      
      for (R in which(Matrix::colSums(parms$biology$spmatrixes[[n]])>0)) {
        Res_tmp[[R]] = Res_tmp[[R]] + res_prodim[[R]]
      }
    }#end for species loop
    
    Res <- lapply(Res_tmp, function(r) sthresh(r, parms$resources$thresh)) #for saving and drop values too close to zero
    
    #loop saving
    if (t %in% parms$save_list){
      
      avail_res$t = rep(t, times = sum(parms$biology$N))
      avail_res$ID = c(1:sum(parms$biology$N))
      avail_res_all = rbind(avail_res_all,avail_res)
      
      for (m in 1:parms$biology$nSp) {
        prod_res_all = rbind(prod_res_all, cbind(sp_prod[[m]], rep(t, times = sum(parms$biology$N[[m]])), spatstat.geom::marks(X[spatstat.geom::marks(X)$sp==m])$id))
      }
      
      
      if (parms$save_res){
        Res_all[[t]] = spatstat.geom::solapply(Res, function(m) spatstat.geom::as.im(as.matrix(m), W = parms$arena$W))
        print(Res_all)
      }
      
      
    }#end register (only if t is in save_list)
    
    
  }#end of time loop
  
  ##final steps
  names(prod_res_all) = c(paste0("R", 1: parms$resources$nRes),"t","ID") #rename for save
  
  print(paste("Resources at end :", sum(Reduce("+", Res))))
  for (i in 1:parms$resources$nRes) {print(paste("Resource", i , ":", sum(Res[[i]]),sep = " "))}
  
  #if parms$save_res, return all resources map (could be improved to not be saved if false anyway)
  if(parms$save_res){
    Res_fin = Res_all
  }       else{
    Res_fin = spatstat.geom::solapply(Res, function(m) spatstat.geom::as.im(as.matrix(m), W = parms$arena$W))
  } #otherwise return only the last = final resource map
  
  return(list(parms = parms, X=X,sp_avail=sp_avail,sp_prod=sp_prod,Res = Res_fin, avail_res_all = avail_res_all, prod_res_all = prod_res_all))#, sps = sps))
  
} #end function
