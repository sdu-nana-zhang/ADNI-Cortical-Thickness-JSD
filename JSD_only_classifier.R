source("src/project.R")
suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages(library(glmnet))
args <- commandArgs(trailingOnly=TRUE)
collect <- length(args)>0 && args[1]=="collect"
prepare_only <- length(args)>0 && args[1]=="prepare"
worker_mode <- length(args)>0 && args[1]=="worker"
if(length(args)>0 && !collect && !prepare_only && !worker_mode)stop("Use prepare, worker ID COUNT, collect, or no arguments")
if(worker_mode && length(args)!=3)stop("worker requires ID and COUNT")
worker <- if(worker_mode)as.integer(args[2]) else 1L
workers <- if(worker_mode)as.integer(args[3]) else 1L
stopifnot(is.finite(worker),is.finite(workers),worker>=1,worker<=workers)
score_root <- stage_dir("score")
root <- stage_dir("jsd_only_standalone")
for(sub in c("protocol","models","results","audit","logs"))dir.create(file.path(root,sub),showWarnings=FALSE)
cfg <- fromJSON(file.path(score_root,"protocol","frozen_protocol.json"))
stopifnot(isTRUE(cfg$frozen_before_fit))
input <- file.path(score_root,"inputs","classifier_input.csv")
if(!file.exists(input))stop("Generate the score-stage classifier_input.csv first")
progress_name <- sprintf("worker_%02d.log",worker)
logmsg <- function(s){cat(s,"\n");flush.console();cat(s,"\n",file=file.path(root,"logs",progress_name),append=TRUE)}
d <- read.csv(input,check.names=FALSE,stringsAsFactors=FALSE,fileEncoding="UTF-8-BOM")
jsd_names <- grep("^JSD_",names(d),value=TRUE)
feature_names <- jsd_names
X <- as.matrix(d[,jsd_names]);storage.mode(X)<-"double";y<-d$Y
stopifnot(nrow(d)==cfg$n,!anyDuplicated(d$PTID),length(jsd_names)==cfg$JSD_count,
          sum(y==0)==cfg$class_counts$CN,sum(y==1)==cfg$class_counts$AD,all(is.finite(X)))
outer <- read.csv(file.path(score_root,"protocol","outer_patient_folds.csv"),fileEncoding="UTF-8-BOM")
inner <- read.csv(file.path(score_root,"protocol","inner_patient_folds.csv"),fileEncoding="UTF-8-BOM")
lt <- sort(cfg$traditional_penalties,decreasing=TRUE)
ratios <- sort(cfg$JSD_penalty_multipliers,decreasing=TRUE)
ng <- length(lt)
grid <- rbind(data.frame(LAMBDA_T=Inf,RATIO=Inf,LAMBDA_J=Inf),
              do.call(rbind,lapply(ratios,function(r)data.frame(LAMBDA_T=lt,RATIO=r,LAMBDA_J=lt*r))))
glmnet.control(fdev=0,devmax=1)
prepare <- function(tr,va){
 a<-X[tr,,drop=FALSE];mu<-colMeans(a);sd<-sqrt(colMeans(sweep(a,2,mu,FUN="-")^2))
 keep<-is.finite(sd)&sd>.Machine$double.eps*pmax(1,abs(mu))
 stopifnot(all(is.finite(mu)),all(is.finite(sd)),sum(keep)>0)
 za<-sweep(sweep(a[,keep,drop=FALSE],2,mu[keep],FUN="-"),2,sd[keep],FUN="/")
 zv<-sweep(sweep(X[va,keep,drop=FALSE],2,mu[keep],FUN="-"),2,sd[keep],FUN="/")
 stopifnot(max(abs(colMeans(za)))<1e-10,max(abs(colMeans(za^2)-1))<1e-10)
 list(x=za,xt=zv,mean=mu,scale=sd,keep=keep)
}
fit_path <- function(z,ztest,ytr,traditional,ratio,tag){
 cols <- c(intersect(traditional,colnames(z)),if(is.finite(ratio))intersect(jsd_names,colnames(z)) else character())
 zi<-z[,cols,drop=FALSE];zv<-ztest[,cols,drop=FALSE]
 pen<-c(rep(1,sum(cols %in% traditional)),rep(ratio,sum(cols %in% jsd_names)))
 stopifnot(all(is.finite(pen)),all(pen>0),length(pen)==ncol(zi))
 fac<-sum(pen)/length(pen)
 design<-cbind(1,zi)
 checkgradient<-function(beta){
  pp<-plogis(design%*%beta)
  gr<-crossprod(design,sweep(pp,1,ytr))/nrow(zi)
  gr[-1,]<-gr[-1,,drop=FALSE]+beta[-1,,drop=FALSE]*(pen%o%lt)
  apply(abs(gr),2,max)
 }
 last<-NULL;good<-FALSE;warnings_all<-character()
 for(attempt in seq_along(cfg$glmnet_thresholds)){
  warns<-character()
  fit<-withCallingHandlers(glmnet(x=zi,y=ytr,family="binomial",alpha=0,lambda=lt*fac,penalty.factor=pen,standardize=FALSE,intercept=TRUE,thresh=cfg$glmnet_thresholds[attempt],maxit=cfg$glmnet_maxit),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")})
  warnings_all<-c(warnings_all,warns)
  if(length(fit$lambda)!=ng || fit$jerr!=0){
   warnings_all<-c(warnings_all,paste("glmnet incomplete path",length(fit$lambda),"jerr",fit$jerr,"threshold",cfg$glmnet_thresholds[attempt]))
   next
  }
  stopifnot(max(abs(fit$lambda-lt*fac))<1e-10)
  beta<-as.matrix(coef(fit));gin<-checkgradient(beta)
  if(all(gin<=cfg$optimizer_gradient_tolerance)){good<-TRUE;break}
 }
 used_fallback<-FALSE
 if(!good){
  used_fallback<-TRUE
  beta<-matrix(0,ncol(design),ng,dimnames=list(c("(Intercept)",cols),NULL))
  beta[1,]<-qlogis(mean(ytr));oldcoef<-as.matrix(coef(fit))
  for(j in seq_len(ng)){
   ix<-which(abs(fit$lambda-lt[j]*fac)<1e-10)
   if(length(ix))beta[,j]<-oldcoef[,ix[1]] else if(j>1)beta[,j]<-beta[,j-1]
   lp<-pen*lt[j]
   fn<-function(b){v<-as.numeric(design%*%b);mean(pmax(v,0)+log1p(exp(-abs(v)))-ytr*v)+.5*sum(lp*b[-1]^2)}
   gr<-function(b){v<-as.numeric(crossprod(design,plogis(design%*%b)-ytr))/nrow(design);v[-1]<-v[-1]+lp*b[-1];v}
   g0<-max(abs(gr(beta[,j])))
   if(g0>cfg$optimizer_gradient_tolerance){
    opt<-optim(beta[,j],fn,gr,method="L-BFGS-B",control=list(maxit=20000,factr=0,pgtol=1e-8,lmm=15))
    beta[,j]<-opt$par
    if(max(abs(gr(beta[,j])))>cfg$optimizer_gradient_tolerance){
     opt<-optim(beta[,j],fn,gr,method="L-BFGS-B",control=list(maxit=40000,factr=0,pgtol=1e-10,lmm=15))
     beta[,j]<-opt$par
    }
    warnings_all<-c(warnings_all,paste("L-BFGS-B numerical polish lambdaT",lt[j],"gradient",max(abs(gr(beta[,j]))),"convergence",opt$convergence,"function_evaluations",opt$counts[1]))
   }
  }
  gin<-checkgradient(beta)
  logmsg(paste("Numerical L-BFGS-B fallback",tag,"max gradient",max(gin)))
 }
 stopifnot(all(gin<=cfg$optimizer_gradient_tolerance),all(is.finite(beta)))
 pred<-plogis(cbind(1,zv)%*%beta)
 if(!used_fallback){reference<-as.matrix(predict(fit,newx=zv,type="response"));stopifnot(max(abs(pred-reference))<1e-10)}
 stopifnot(all(is.finite(pred)))
 di<-data.frame(TAG=tag,LAMBDA_T=lt,LAMBDA_J=if(is.finite(ratio))lt*ratio else Inf,RATIO=ratio,P=ncol(zi),GRAD_INF=gin,CONVERGED=TRUE,ATTEMPTS=attempt+as.integer(used_fallback),NPASSES=fit$npasses,JERR=0,WARNING=if(length(warnings_all))paste(unique(warnings_all),collapse="; ") else "")
 list(pred=pred,beta=beta,cols=cols,pen=pen,diagnostics=di)
}
choose <- function(loss,grid){
 ix<-which(loss<=min(loss)+1e-10*max(1,abs(min(loss))))
 q<-grid[ix,,drop=FALSE]
 ix[order(!is.infinite(q$LAMBDA_J),-q$LAMBDA_J,-q$LAMBDA_T)[1]]
}

fingerprint <- unname(tools::md5sum(c(input,
 file.path(score_root,"protocol","frozen_protocol.json"),
 file.path(score_root,"protocol","frozen_protocol.R"),
 file.path(score_root,"protocol","outer_patient_folds.csv"),
 file.path(score_root,"protocol","inner_patient_folds.csv"),
 file.path(REPO_ROOT,"JSD_only_classifier.R"))))
signature <- json_encode(list(model="JSD_ONLY",fingerprints=as.list(fingerprint)))
signature_path <- file.path(root,"protocol","input_signature.json")
if(file.exists(signature_path)){
 stopifnot(identical(paste(readLines(signature_path,warn=FALSE),collapse="\n"),signature))
}else{
 if(collect || worker_mode)stop("Run the prepare command before workers or collection")
 writeLines(signature,signature_path,useBytes=TRUE)
}
if(prepare_only){cat("JSD-only inputs and protocol prepared.\n");quit(save="no",status=0)}
started <- proc.time()[3]
objects <- list()
for(re in seq_along(cfg$repeat_seeds)){
 of <- outer[outer$REPEAT==re,]
 stopifnot(identical(as.character(of$PTID),as.character(d$PTID)),identical(as.integer(of$ROW1),seq_len(nrow(d))))
 for(fo in seq_len(cfg$outer_folds)){
  if(!collect && (((re-1)*cfg$outer_folds+fo-1) %% workers+1L)!=worker)next
  key <- sprintf("repeat%02d_fold%02d",re,fo)
  checkpoint <- file.path(root,"models",paste0(key,".rds"))
  if(file.exists(checkpoint)){
   o<-readRDS(checkpoint);stopifnot(identical(o$protocol_md5,fingerprint))
   objects[[key]]<-o;next
  }
  if(collect)stop(paste("Missing checkpoint",key))
  tr<-which(of$OUTER_FOLD!=fo);te<-which(of$OUTER_FOLD==fo)
  inf<-inner[inner$REPEAT==re & inner$OUTER_FOLD==fo,]
  stopifnot(identical(as.integer(inf$ROW1),as.integer(tr)),identical(as.character(inf$PTID),as.character(d$PTID[tr])),!length(intersect(tr,te)))
  ip<-matrix(NA_real_,length(tr),nrow(grid));states<-list();diagnostics<-list();partition<-list();nd<-0
  for(fi in seq_len(cfg$inner_folds)){
   it<-tr[inf$INNER_FOLD!=fi];iv<-tr[inf$INNER_FOLD==fi];local<-which(inf$INNER_FOLD==fi)
   stopifnot(!length(intersect(it,iv)),!length(intersect(it,te)),!length(intersect(iv,te)))
   st<-prepare(it,iv)
   states[[as.character(fi)]]<-list(train=it,validation=iv,mean=st$mean,scale=st$scale,keep=st$keep)
   ip[local,1]<-mean(y[it])
   for(k in seq_along(ratios)){
    fit<-fit_path(st$x,st$xt,y[it],character(),ratios[k],paste(key,"inner",fi,"ratio",ratios[k]))
    ip[local,1+(k-1)*ng+seq_len(ng)]<-fit$pred
    nd<-nd+1;diagnostics[[nd]]<-fit$diagnostics
   }
   partition[[fi]]<-data.frame(REPEAT=re,OUTER_FOLD=fo,INNER_FOLD=fi,N_TRAIN=length(it),N_VALIDATION=length(iv),N_OUTER_TEST=length(te),N_OVERLAP=0)
   logmsg(sprintf("%s inner %d/%d complete; elapsed %.1f s",key,fi,cfg$inner_folds,proc.time()[3]-started))
  }
  stopifnot(all(is.finite(ip)))
  pp<-pmin(pmax(ip,1e-15),1-1e-15)
  loss<-colMeans(-y[tr]*log(pp)-(1-y[tr])*log1p(-pp))
  selected<-choose(loss,grid);g<-grid[selected,]
  st<-prepare(tr,te)
  if(is.infinite(g$RATIO)){
   pred<-rep(mean(y[tr]),length(te));beta<-matrix(qlogis(mean(y[tr])),1,1,dimnames=list("(Intercept)",NULL))
   features<-character();penalty<-numeric();grad<-0
  } else {
   fit<-fit_path(st$x,st$xt,y[tr],character(),g$RATIO,paste(key,"outer"))
   li<-which(lt==g$LAMBDA_T);stopifnot(length(li)==1)
   pred<-fit$pred[,li];beta<-fit$beta[,li,drop=FALSE];features<-fit$cols;penalty<-fit$pen*g$LAMBDA_T
   grad<-fit$diagnostics$GRAD_INF[li];nd<-nd+1;diagnostics[[nd]]<-fit$diagnostics
  }
  params<-data.frame(MODEL="JSD_ONLY",REPEAT=re,OUTER_FOLD=fo,TRAIN_N=length(tr),TEST_N=length(te),
                     LAMBDA_T=g$LAMBDA_T,LAMBDA_J=g$LAMBDA_J,RATIO=g$RATIO,INNER_LOGLOSS=loss[selected],
                     P=length(features),GRAD_INF=grad,JSD_OFF=is.infinite(g$RATIO))
  gg<-grid;gg$REPEAT<-re;gg$OUTER_FOLD<-fo;gg$INNER_LOGLOSS<-loss;gg$SELECTED<-seq_len(nrow(grid))==selected
  o<-list(protocol_md5=fingerprint,repeat_id=re,outer_fold=fo,train=tr,test=te,
          outer_preprocessing=list(mean=st$mean,scale=st$scale,keep=st$keep),inner_preprocessing=states,
          inner_predictions=ip,inner_grid=gg,parameters=params,diagnostics=do.call(rbind,diagnostics),
          partition_audit=do.call(rbind,partition),
          model=list(beta=beta,features=features,mean=st$mean[features],scale=st$scale[features],penalty=penalty),predictions=pred)
  stopifnot(all(is.finite(pred)),all(pred>=0),all(pred<=1))
  saveRDS(o,checkpoint,compress="gzip");objects[[key]]<-o
  logmsg(sprintf("%s COMPLETE; selected lambdaJ %.6g; elapsed %.1f s",key,g$LAMBDA_J,proc.time()[3]-started))
 }
}
if(!collect && workers>1L){logmsg(sprintf("WORKER %d COMPLETE",worker));quit(save="no",status=0)}
stopifnot(length(objects)==length(cfg$repeat_seeds)*cfg$outer_folds)
rows<-lapply(objects,function(o)data.frame(PTID=d$PTID[o$test],ROW1=o$test,CLASS=d$CLASS[o$test],Y=y[o$test],REPEAT=o$repeat_id,OUTER_FOLD=o$outer_fold,MODEL="JSD_ONLY",P_AD=o$predictions))
write.csv(do.call(rbind,rows),file.path(root,"results","OOF_predictions_long.csv"),row.names=FALSE,fileEncoding="UTF-8")
write.csv(do.call(rbind,lapply(objects,`[[`,"parameters")),file.path(root,"results","selected_parameters.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(objects,`[[`,"inner_grid")),file.path(root,"results","inner_grid_losses.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(objects,`[[`,"diagnostics")),file.path(root,"audit","optimizer_diagnostics.csv"),row.names=FALSE)
write.csv(do.call(rbind,lapply(objects,`[[`,"partition_audit")),file.path(root,"audit","partition_checks.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,"audit","R_sessionInfo.txt"))
logmsg(sprintf("COMPLETE: %d participants, %d outer models, %d OOF predictions",nrow(d),length(objects),nrow(do.call(rbind,rows))))

evaluate_auc <- function(result_dir){
 python <- Sys.getenv("ADNI_PYTHON", "")
 if(!nzchar(python))python <- unname(Sys.which("python"))
 if(!nzchar(python))python <- unname(Sys.which("python3"))
 if(!nzchar(python))stop("Python 3 is required for the original bootstrap; set ADNI_PYTHON")
 code <- c(
 "import csv, random, sys",
 "from pathlib import Path",
 "root = Path(sys.argv[1])",
 "with (root / 'OOF_predictions_long.csv').open(encoding='utf-8-sig', newline='') as f:",
 "    rows = list(csv.DictReader(f))",
 "def auc(y,s):",
 "    order=sorted(range(len(y)),key=lambda i:s[i]);ranks=[0.]*len(y);i=0",
 "    while i<len(y):",
 "        j=i",
 "        while j+1<len(y) and s[order[j+1]]==s[order[i]]:j+=1",
 "        rank=(i+j+2)/2",
 "        for k in range(i,j+1):ranks[order[k]]=rank",
 "        i=j+1",
 "    n1=sum(y);n0=len(y)-n1",
 "    return (sum(ranks[i] for i in range(len(y)) if y[i]==1)-n1*(n1+1)/2)/(n1*n0)",
 "v={};labels={};repeats={};seen=set()",
 "for r in rows:",
 "    assert r['MODEL']=='JSD_ONLY'",
 "    key=(r['PTID'],r['REPEAT'])",
 "    assert key not in seen",
 "    seen.add(key)",
 "    v.setdefault(r['PTID'],[]).append(float(r['P_AD']))",
 "    labels[r['PTID']]=int(r['Y'])",
 "    repeats.setdefault(int(r['REPEAT']),[]).append(r)",
 "ids=list(v)",
 "assert all(len(v[k])==5 for k in ids) and len(repeats)==5",
 "y=[labels[k] for k in ids];p=[sum(v[k])/5 for k in ids]",
 "a0=[i for i,x in enumerate(y) if x==0];a1=[i for i,x in enumerate(y) if x==1]",
 "rng=random.Random(2026102401);boot=[]",
 "for _ in range(2000):",
 "    ix=[rng.choice(a0) for _ in a0]+[rng.choice(a1) for _ in a1]",
 "    boot.append(auc([y[i] for i in ix],[p[i] for i in ix]))",
 "b=sorted(boot)",
 "result=dict(MODEL='JSD_ONLY',AUC=auc(y,p),CI_LOW=b[50],CI_HIGH=b[1950],N_PATIENTS=len(y),N_CN=len(a0),N_AD=len(a1),N_BOOTSTRAP=2000,SEED=2026102401)",
 "def save(name,data):",
 "    with (root/name).open('w',encoding='utf-8-sig',newline='') as f:",
 "        writer=csv.DictWriter(f,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)",
 "save('classifier_performance.csv',[result])",
 "summary=[dict(MODEL='JSD_ONLY',REPEAT=re,AUC=auc([int(r['Y']) for r in data],[float(r['P_AD']) for r in data])) for re,data in repeats.items()]",
 "save('repeat_AUC.csv',summary)",
 "print('JSD_ONLY: AUC %.6f (95%% CI %.6f-%.6f); n=%d' % (result['AUC'],result['CI_LOW'],result['CI_HIGH'],len(y)))")
 temp <- tempfile(fileext=".py")
 on.exit(unlink(temp),add=TRUE)
 writeLines(code,temp,useBytes=TRUE)
 status <- system2(python,c(shQuote(temp),shQuote(result_dir)))
 if(!identical(status,0L))stop("AUC evaluation failed")
}
evaluate_auc(file.path(root,"results"))
