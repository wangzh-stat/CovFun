library(fda)
library(doParallel)
library(foreach)
library(MASS)

registerDoParallel(cores=48)

load("./CIDR.RData")

#####################################
## case = 1 is for July
## try case = 2,3,4,5,6 to calculate
## results for August to December
#####################################
C <- 10

mydata <- c()
for(i in c(1:p)){
  mydata <- c(mydata, c(t(data[[i]])))
}

CIDR <- c()
for(i in c(1:(p*n))){
  temp <- mydata[((i-1)*79+1):(i*79)]
  temp_return <- 100*(log(temp[2:79]) - log(temp[1]))
  CIDR <- c(CIDR, temp_return)
}

Date <- rep(rep(c(1:251), each = 78), p)
Time <- rep(c(1:78), n*p)
data.fit <- data.frame(Stock = rep(stocks_info$stocks, each = 78*n),
                       CIDR = CIDR, Date = Date, Time = Time)

u.seq <- c(1:78)

####################
## estimators
####################
## DIGIT estimator
DIGIT.estimator <- function(y.list, cov.sample, C, r){
  p <- ncol(y.list[[1]])
  n <- nrow(y.list[[1]])
  
  ## matrix Sigma^T
  mat.T <- matrix(0, nrow = p, ncol = p)
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      mat.T <- mat.T + cov.sample[[u,v]]%*%t(cov.sample[[u,v]])
    }
  }
  mat.T <- mat.T/length(u.seq)^2
  
  r.F <- r
  
  ## estimate B
  eigen.mat.T <- eigen(mat.T)
  id.eigen <- order(eigen.mat.T$values, decreasing=TRUE)[1:r.F]
  B.hat <- sqrt(p)*eigen.mat.T$vectors[, id.eigen]
  
  ## estimate f
  f.hat.list <- list()
  for(u in c(1:length(u.seq))){
    f.hat.list[[u]] <- y.list[[u]]%*%B.hat/p
  }
  
  ## estimate Sigma.f
  Sigma.f.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.f.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.f.hat[[u,v]] <- t(f.hat.list[[u]])%*%f.hat.list[[v]]/n
    }
  }
  
  ## estimate varepsilon
  varep.hat.list <- list()
  for(u in c(1:length(u.seq))){
    varep.hat.list[[u]] <- y.list[[u]]-f.hat.list[[u]]%*%t(B.hat)
  }
  
  ## estimate Sigma.varepsilon.A
  Sigma.varep.A.hat <- adap.thres(varep.hat.list, C)
  
  ## estimate Sigma.y
  Sigma.y.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.y.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.y.hat[[u,v]] <- B.hat%*%Sigma.f.hat[[u,v]]%*%t(B.hat) + 
        Sigma.varep.A.hat[[u,v]]
    }
  }
  
  return(Sigma.y.hat)
}

## FPOET estimator
FPOET.estimator <- function(y.list, cov.sample, C, r){
  p <- ncol(y.list[[1]])
  n <- nrow(y.list[[1]])
  
  ## scalar matrix of cov.sample
  mat.L <- matrix(NA, nrow = p*length(u.seq), ncol = p*length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      mat.L[((u-1)*p+1):(u*p), ((v-1)*p+1):(v*p)] <- 
        cov.sample[[u,v]]/length(u.seq)
    }
  }
  
  r.L <- r
  
  ## estimate f
  mat.YtY <- matrix(0, n, n)
  for(u in c(1:(length(u.seq)))){
    mat.YtY <- mat.YtY + y.list[[u]]%*%t(y.list[[u]])
  }
  mat.YtY <- mat.YtY/length(u.seq)
  eigen.mat.YtY <- eigen(mat.YtY)
  id.eigen <- order(eigen.mat.YtY$values, decreasing=TRUE)[1:r.L]
  F.hat <- sqrt(n)*eigen.mat.YtY$vectors[, id.eigen]
  
  ## estimate Gamma
  Gamma.hat.list <- list()
  for(u in c(1:length(u.seq))){
    Gamma.hat.list[[u]] <- t(y.list[[u]])%*%F.hat/n
  }
  
  ## estimate varepsilon
  varep.hat.list <- list()
  for(u in c(1:length(u.seq))){
    varep.hat.list[[u]] <- y.list[[u]]-F.hat%*%t(Gamma.hat.list[[u]])
  }
  
  ## estimate Sigma.varepsilon.A
  Sigma.varep.A.hat <- adap.thres(varep.hat.list, C)
  
  ## estimate Sigma.y
  Sigma.y.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.y.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.y.hat[[u,v]] <- Gamma.hat.list[[u]]%*%t(Gamma.hat.list[[v]]) + 
        Sigma.varep.A.hat[[u,v]]
    }
  }
  
  return(Sigma.y.hat)
}

## GQW estimator
GQW.estimator <- function(y.list, cov.sample, C, r){
  p <- ncol(y.list[[1]])
  n <- nrow(y.list[[1]])
  
  ## ACV k=1
  ACV.1 <- as.list(c(1:length(u.seq)^2))
  dim(ACV.1) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      ACV.1[[u,v]] <- t(y.list[[u]][2:n,])%*%(y.list[[v]][1:(n-1),])/(n-1)
    }
  }
  
  ## ACV k=2
  ACV.2 <- as.list(c(1:length(u.seq)^2))
  dim(ACV.2) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      ACV.2[[u,v]] <- t(y.list[[u]][3:n,])%*%(y.list[[v]][1:(n-2),])/(n-2)
    }
  }
  
  ## list W
  Q <- matrix(rnorm(p*(r+3), 0, 1), nrow = p)
  W.list <- list()
  for(u in c(1:length(u.seq))){
    W.list[[u]] <- Q%*%solve(t(Q)%*%cov.sample[[u,u]]%*%Q)%*%t(Q)
  }
  
  ## matrix M
  mat.M <- matrix(0, nrow = p, ncol = p)
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      mat.M <- mat.M + ACV.1[[u,v]]%*%W.list[[v]]%*%t(ACV.1[[u,v]]) + 
        ACV.2[[u,v]]%*%W.list[[v]]%*%t(ACV.2[[u,v]])
    }
  }
  mat.M <- mat.M/length(u.seq)^2
  
  r.F <- r
  
  ## estimate B
  eigen.mat.M <- eigen(mat.M)
  id.eigen <- order(eigen.mat.M$values, decreasing=TRUE)[1:r.F]
  B.hat <- sqrt(p)*eigen.mat.M$vectors[, id.eigen]
  
  ## estimate f
  f.hat.list <- list()
  for(u in c(1:length(u.seq))){
    f.hat.list[[u]] <- y.list[[u]]%*%B.hat/p
  }
  
  ## estimate Sigma.f
  Sigma.f.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.f.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.f.hat[[u,v]] <- t(f.hat.list[[u]])%*%f.hat.list[[v]]/n
    }
  }
  
  ## estimate varepsilon
  varep.hat.list <- list()
  for(u in c(1:length(u.seq))){
    varep.hat.list[[u]] <- y.list[[u]]-f.hat.list[[u]]%*%t(B.hat)
  }
  
  ## estimate Sigma.varepsilon.A
  Sigma.varep.A.hat <- adap.thres(varep.hat.list, C)
  
  ## estimate Sigma.y
  Sigma.y.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.y.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.y.hat[[u,v]] <- B.hat%*%Sigma.f.hat[[u,v]]%*%t(B.hat) + 
        Sigma.varep.A.hat[[u,v]]
    }
  }
  
  return(Sigma.y.hat)
}

## adaptive functional thresholding
adap.thres <- function(varep.hat.list, C){
  p <- ncol(varep.hat.list[[1]])
  n <- nrow(varep.hat.list[[1]])
  
  ## set the threshold value
  lambda <- C*(sqrt(log(p)/n)+sqrt(1/p))
  
  ## Sigma.varepsilon
  Sigma.varep.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.varep.hat) <- c(length(u.seq), length(u.seq))
  ## variance of Sigma.varepsilon
  Theta <- as.list(c(1:length(u.seq)^2))
  dim(Theta) <- c(length(u.seq), length(u.seq))
  
  ## HS norms
  HS_norm_Sigma <- matrix(0, p, p)
  HS_norm_Theta <- matrix(0, p, p)
  
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.varep.hat[[u,v]] <- t(varep.hat.list[[u]])%*%varep.hat.list[[v]]/n
      
      Theta[[u,v]] <- t(varep.hat.list[[u]]^2)%*%(varep.hat.list[[v]]^2)/n - 
        Sigma.varep.hat[[u,v]]^2
      
      HS_norm_Sigma <- HS_norm_Sigma + (Sigma.varep.hat[[u,v]])^2
      HS_norm_Theta <- HS_norm_Theta + Theta[[u,v]]
    }
  }
  
  ## normalization
  HS_norm_Sigma <- sqrt(HS_norm_Sigma / length(u.seq)^2)
  HS_norm_Theta <- sqrt(HS_norm_Theta / length(u.seq)^2)
  
  ## Sigma.varepsilon.A
  indicator <- ifelse(HS_norm_Sigma > lambda*HS_norm_Theta, 1, 0)
  Sigma.varep.A.hat <- as.list(c(1:length(u.seq)^2))
  dim(Sigma.varep.A.hat) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      Sigma.varep.A.hat[[u,v]] <- Sigma.varep.hat[[u,v]] * indicator
    }
  }
  
  return(Sigma.varep.A.hat)
}


####################
## risk
####################

get.alloc <- function(sigma){
  p <- nrow(sigma[[1,1]])
  mat <- matrix(NA, nrow = p*length(u.seq), ncol = p*length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      mat[((u-1)*p+1):(u*p), ((v-1)*p+1):(v*p)] <- 
        sigma[[u,v]]
    }
  }
  eigen.res <- eigen(mat)
  mat.inv <- eigen.res$vectors[, 1:50]%*%
    diag(c(1/eigen.res$values[1:50]))%*%
    t(eigen.res$vectors[, 1:50])
  
  omega.v <- mat.inv%*%rep(1, p*length(u.seq))/length(u.seq)
  omega.int <- as.numeric(t(rep(1, p*length(u.seq)))%*%
                            mat.inv%*%rep(1, p*length(u.seq))/length(u.seq)^2)
  omega.list <- list()
  for(u in 1:78){
    omega.list[[u]] <- omega.v[((u-1)*p+1):(u*p)]
    omega.list[[u]] <- omega.list[[u]]/omega.int
  }
  
  return(omega.list)
}

get.risk <- function(omega, cov){
  risk.list <- as.list(c(1:length(u.seq)^2))
  dim(risk.list) <- c(length(u.seq), length(u.seq))
  risk.sum <- 0
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      risk.list[[u,v]] <- t(omega[[u]])%*%cov[[u,v]]%*%omega[[v]]
      risk.sum <- risk.sum + as.numeric(risk.list[[u,v]])
    }
  }
  risk.sum <- risk.sum / length(u.seq)^2
  
  return(risk.sum)
}


######################
## experiment
######################

## for parallel computing
para.comp <- function(case, C){
  ## the functional data
  y.train <- list()
  for(u in 1:78){
    y.train[[u]] <- matrix(NA, nrow = 21*6, ncol = p)
    for(d in c(1:(21*6))){
      y.train[[u]][d,] <- 
        data.fit[which(data.fit$Time == u & data.fit$Date == (d+(case-1)*21)), 
                 "CIDR"]
    }
  }
  
  y.test <- list()
  if(case != 6){
    for(u in 1:78){
      y.test[[u]] <- matrix(NA, nrow = 21, ncol = p)
      for(d in c(1:21)){
        y.test[[u]][d,] <- 
          data.fit[which(data.fit$Time == u & data.fit$Date == (d+(case+5)*21)), 
                   "CIDR"]
      }
    }
  }
  if(case == 6){
    for(u in 1:78){
      y.test[[u]] <- matrix(NA, nrow = 21, ncol = p)
      for(d in c(1:21)){
        y.test[[u]][d,] <- 
          data.fit[which(data.fit$Time == u & data.fit$Date == (d + 230)), "CIDR"]
      }
    }
  }
  
  ## average processing
  y.train.raw <- y.train
  y.test.raw <- y.train
  y.train.mean <- list()
  y.test.mean <- list()
  for(u in u.seq){
    mean.train.temp <- colMeans(y.train[[u]])
    mean.test.temp <- colMeans(y.test[[u]])
    y.train.mean[[u]] <- mean.train.temp
    y.test.mean[[u]] <- mean.test.temp
    y.train[[u]] <- t(t(y.train[[u]]) - mean.train.temp)
    y.test[[u]] <- t(t(y.test[[u]]) - mean.test.temp)
  }
  
  ## sample covariance
  cov.sample.train <- as.list(c(1:length(u.seq)^2))
  dim(cov.sample.train) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      cov.sample.train[[u,v]] <- t(y.train[[u]])%*%y.train[[v]]/(21*6)
    }
  }
  
  cov.sample.test <- as.list(c(1:length(u.seq)^2))
  dim(cov.sample.test) <- c(length(u.seq), length(u.seq))
  for(u in c(1:length(u.seq))){
    for(v in c(1:length(u.seq))){
      cov.sample.test[[u,v]] <- t(y.test[[u]])%*%y.test[[v]]/21
    }
  }
  
  get.result <- function(C, r){
    sigma.DIGIT <- DIGIT.estimator(y.train, cov.sample.train, C, r)
    sigma.FPOET <- FPOET.estimator(y.train, cov.sample.train, C=2, r)
    sigma.GQW <- GQW.estimator(y.train, cov.sample.train, C, r)
    
    omega.DIGIT <- get.alloc(sigma.DIGIT)
    omega.FPOET <- get.alloc(sigma.FPOET)
    omega.GQW <- get.alloc(sigma.GQW)
    omega.Sample <- get.alloc(cov.sample.train)
    
    r1 <- get.risk(omega.DIGIT, cov.sample.test)
    r2 <- get.risk(omega.FPOET, cov.sample.test)
    r3 <- get.risk(omega.GQW, cov.sample.test)
    r4 <- get.risk(omega.Sample, cov.sample.test)
    risk <- c(r1, r2, r3, r4)
    
    return(c(risk))
  }
  
  risk.1 <- get.result(C, r = 1)
  risk.1
  
  risk.2 <- get.result(C, r = 3)
  risk.2
  
  risk.3 <- get.result(C, r = 5)
  risk.3
  
  risk.4 <- get.result(C, r = 7)
  risk.4
  
  risk.5 <- get.result(C, r = 9)
  risk.5
  
  risk.6 <- get.result(C, r = 11)
  risk.6
  
  risk <- c(rbind(risk.1, risk.2, risk.3, risk.4, risk.5, risk.6))
  
  return(risk)
}

set.seed(999)
## experiment settings
risk <- foreach(case = 1:6, .combine=cbind, .packages = c("MASS", "fda"), 
                .verbose=FALSE) %dopar% para.comp(case, C)

write.csv(risk, paste0("./C=",C,".csv"), 
          row.names = FALSE)

