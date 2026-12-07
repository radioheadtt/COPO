args<-commandArgs(TRUE)
root<-dirname(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))))
source(file.path(root,'R/runtime.R'));source(file.path(root,'R/copo.R'));
seed<-function(...){h<-104729;key<-paste(vapply(list(...),function(x)paste(x,collapse=','),character(1)),collapse='|');for(byte in as.integer(charToRaw(enc2utf8(key))))h<-(131*h+byte+1)%%2147483647;as.integer(if(h==0)1 else h)}
output<-if(length(args))args[1] else stop('Provide a new output RDS path.')
if(file.exists(output))stop('Output already exists.')
n<-200L;p<-2000L;id<-'gaussian-n200-p2000-d6-volume';basis<-matrix(0,p,2);basis[1:1000,1]<-sqrt(2/p);basis[1001:2000,2]<-sqrt(2/p);centers<-diag(6/sqrt(2),2)%*%t(basis)
fixture<-lapply(1:100,function(rep){
 data_seed<-seed(20261030L,'main','data',id,rep)
 d<-copo_with_seed(data_seed,function(){truth<-sample(rep(1:2,each=n/2));noise<-matrix(rnorm(n*p),n);noise<-noise*sqrt(c(1.8,.2)[truth]);list(X=noise+centers[truth,,drop=FALSE],truth=truth)})
 base_seed<-seed(20261030L,'main','fitting',id,rep);gram<-tcrossprod(d$X);diag(gram)<-0
 fit<-copo_with_seed(seed(base_seed,'dd_embedding'),function()RSpectra::eigs_sym(gram,2,which='LA',opts=list(tol=1e-10,maxitr=3000L,initvec=seq_len(n)/n)))
 stopifnot(fit$nconv==2);U<-fit$vectors[,order(fit$values,decreasing=TRUE),drop=FALSE]
 initial<-lapply(1:10,function(j)copo_with_seed(seed(base_seed,'oracle',j,.2),function(){z<-d$truth;for(k in 1:2)z[sample(which(d$truth==k),20)]<-3L-k;z}))
 list(U=U,truth=as.integer(d$truth),initial=initial,data_seed=data_seed)
})
saveRDS(fixture,output,compress='xz')
