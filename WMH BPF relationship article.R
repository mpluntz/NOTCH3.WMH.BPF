library(data.table)
library(mgcv)

load("UKB data.Rdata")
#loads the data used: a data table "data.UKB" with the variables which we defined

for(var in colnames(data.UKB)) if(is.logical(data.UKB[[var]])){
  data.UKB[[var]] = data.UKB[[var]]*1
}
rm(var)

data.UKB[,has.MRI.full := (!is.na(FSL.WMH) & !is.na(FSL.BPF))*1]

data.UKB.MRI = data.UKB[has.MRI.full == 1,.(eid = f.eid,
                                            sex.male,
                                            age = age.MRI,
                                            WMH = FSL.WMH,
                                            BPF = FSL.BPF,
                                            is.notch3 = 1*(type != "no.notch3"),
                                            nb.lacunes)]
                                               

data.UKB.MRIandfactors = data.UKB[has.MRI.full == 1,.(eid = f.eid,
                                                      sex.male,
                                                      age = age.MRI,
                                                      hypercholesterolemia = hypercholesterolemia.atMRI,
                                                      hypertension = hypertension.atMRI,
                                                      diabetes = diabetes.atMRI,
                                                      tobacco = tobacco.everoccasionally.atMRI,
                                                      alcohol = alcohol.daily.atMRI,
                                                      stroke = stroke.atMRI,
                                                      fluid.intelligence = fluid.intelligence.atMRI,
                                                      WMH = FSL.WMH,
                                                      BPF = FSL.BPF,
                                                      is.notch3 = 1*(type != "no.notch3"),
                                                      mut.status = ifelse(type != "no.notch3","Notch3-Cys carrier","Non-carrier"),
                                                      nb.lacunes,
                                                      has.lacunes = 1*(nb.lacunes > 0))]
                                                         
nall = nrow(data.UKB.MRI)



#### Auxiliary functions ####

### function used to build summary statistics and comparison tables (Table 1, Table S1-a and S1-b) ###

make_stats_table = function(data,varlist,type,filter=NULL,roundcoeff=10,force.continuous=NULL){
  mynrows = 2*length(varlist) - 1 + sum(sapply(varlist,length))
  colnamesbase = c("Description","Variable name","Data displayed")
  if(is.null(filter)) mycolnames = c(colnamesbase, type$types)
  if(!is.null(filter)) mycolnames = c(colnamesbase, paste0(rep(type$types,2),rep(c("",filter$suffix),each=length(type$types))) )
  res = matrix("",mynrows,length(mycolnames))
  rownames(res) = rep("",mynrows)
  colnames(res) = mycolnames
  rowind = 0
  for(varcat in names(varlist)){
    rowind = rowind + 1
    res[rowind,1] = varcat
    rowind = rowind + 1
    for(varname in names(varlist[[varcat]])){
      datavect = data[[varname]]
      if(!all(is.numeric(datavect))) print(varname)
      var.type = ifelse(is.logical(datavect) | all(datavect %in% c(0,1,NA)), "binary",
                        ifelse(all(datavect == round(datavect),na.rm=TRUE), "integer", "continuous"))
      if(!is.null(force.continuous)) if(varname %in% force.continuous) var.type = "continuous"
      res[rowind,1] = varlist[[varcat]][varname]
      res[rowind,2] = varname
      if(var.type == "binary"){
        res[rowind,3] = "n (%) [N]"
      }else if(var.type == "integer"){
        res[rowind,3] = "median (quartiles) [N]"
      }else res[rowind,3] = "mean ± st. dev. [N]"
      for(typename in type$types){
        filtvects = list(datavect[data[[type$varname]] == typename])
        cnames = typename
        if(!is.null(filter)){
          filtvects[[2]] = datavect[data[[type$varname]] == typename & data[[filter$varname]] == filter$value]
          cnames[2] = paste0(typename, filter$suffix)
        }
        for(j in 1:length(filtvects)){
          N = sum(!is.na(filtvects[[j]]))
          if(var.type == "binary"){
            num1 = sum(filtvects[[j]],na.rm = TRUE)
            num2 = round(1000*mean(filtvects[[j]],na.rm = TRUE))/10
            num2 = paste(num2,"%")
          }else if(var.type == "integer"){
            num1 = round(roundcoeff*median(filtvects[[j]],na.rm = TRUE))/roundcoeff
            q1 = round(roundcoeff*quantile(filtvects[[j]],0.25,na.rm = TRUE))/roundcoeff
            q3 = round(roundcoeff*quantile(filtvects[[j]],0.75,na.rm = TRUE))/roundcoeff
            num2 = paste0(q1," - ",q3)
          }else{
            num1 = round(roundcoeff*mean(filtvects[[j]],na.rm = TRUE))/roundcoeff
            num2 = round(roundcoeff*sd(filtvects[[j]],na.rm = TRUE))/roundcoeff
          }
          if(var.type == "continuous") resstr = paste0(num1," ± ",num2," [",N,"]") else resstr = paste0(num1," (",num2,") [",N,"]")
          res[rowind,cnames[j]] = resstr
        }
      }
      rowind = rowind + 1
    }
  }
  return(res)
}

### function used to build linear model estimation result tables (Table 2 (A) and Table S4) ###

make_lmres_table = function(lmres,modelname = "Linear model"){
  coeffmat = summary(lmres)$coefficients
  roundedcoeffmat = matrix(as.character(round(coeffmat,3)),dim(coeffmat))
  dimnames(roundedcoeffmat) = dimnames(coeffmat)
  roundedcoeffmat[,"t value"] = as.character(round(coeffmat[,"t value"],2))
  exponent = floor(log(abs(coeffmat))/log(10))
  rewrite = abs(coeffmat) < 10^(-3) & coeffmat != 0
  roundedcoeffmat[rewrite] = paste0(round(coeffmat/10^(exponent))[rewrite],".10^",exponent[rewrite])
  valcol = paste0(roundedcoeffmat[,"Estimate"]," ± ",roundedcoeffmat[,"Std. Error"],
                  " (p = ",roundedcoeffmat[,"Pr(>|t|)"],
                  ", t = ",roundedcoeffmat[,"t value"],")")
  varnamecol = row.names(coeffmat)
  result = data.frame(Variable = varnamecol, Result = valcol)
  colnames(result)[2] = modelname
  return(result)
}


#### Model fits ####

#additive model with two splines and all interactions (M4)
gamres.allinteractions = gam(BPF ~ sex.male + s(age) + s(WMH) + is.notch3 +
                               sex.male:scale(age,scale=FALSE) + scale(age,scale=FALSE):scale(WMH,scale=FALSE) + sex.male:scale(WMH,scale=FALSE) +
                               is.notch3:sex.male + is.notch3:scale(age,scale=FALSE) + is.notch3:scale(WMH,scale=FALSE),
                             data = data.UKB.MRI)
summary(gamres.allinteractions)

#additive model with two splines and all significant interactions (M3)
#Regression fit to be used in Table 2 (B), Figure 3 and Figure S2
gamres = gam(BPF ~ sex.male + s(age) + s(WMH) + is.notch3 + sex.male:scale(age,scale=FALSE) +
               scale(age,scale=FALSE):scale(WMH,scale=FALSE) +
               is.notch3:scale(WMH,scale=FALSE), data = data.UKB.MRI)
summary(gamres)



#### GRAPHICAL ABSTRACT FIGURE ####

WMHrange = seq(0,4,0.01)
age.median = median(data.UKB.MRI[,age])
n = length(WMHrange)

BPFrange = c(79,84)
svg(filename = "plots/Graphical abstract WMH BPF V2.svg",   # The directory you want to save the file in
    width = 6, height = 6)

dataset.predict = data.table(sex.male = rep(1/2,n), age = rep(age.median,n), WMH = WMHrange, is.notch3 = rep(1,n))
pred = predict(gamres,dataset.predict,se.fit=TRUE)
plot(WMHrange,pred$fit,col='red',type='l',
     xlab='',ylab = '',ylim = BPFrange, las = 1)
points(WMHrange,pred$fit+1.96*pred$se.fit,col='red',type='l',lty='dotted')
points(WMHrange,pred$fit-1.96*pred$se.fit,col='red',type='l',lty='dotted')

dataset.predict = data.table(sex.male = rep(1/2,n), age = rep(age.median,n), WMH = WMHrange, is.notch3 = rep(0,n))
pred = predict(gamres,dataset.predict,se.fit=TRUE)
points(WMHrange,pred$fit,col='black',type='l')
points(WMHrange,pred$fit+1.96*pred$se.fit,col='black',type='l',lty='dotted')
points(WMHrange,pred$fit-1.96*pred$se.fit,col='black',type='l',lty='dotted')

dev.off()


#### ARTICLE TABLES ####

### stats table of the complete brain MRI population (Table 1) ###

type = list(varname = "mut.status",
            types = c("Notch3-Cys carrier","Non-carrier"))
varlist = list(Demographics = c(age = "Age", sex.male = "Male sex"),
               Risk.factors = c(hypertension = "Hypertension",
                                hypercholesterolemia = "Hypercholesterolemia",
                                diabetes = "Diabetes",
                                tobacco = "History of smoking",
                                alcohol = "Daily alcohol consumption"),
               Outcomes = c(stroke = "Stroke",
                            fluid.intelligence = "Fluid intelligence score"),
               MRI = c(BPF = "BPF (% of TiV)",
                       WMH = "WMH volume (% of TiV)",
                       nb.lacunes = "Number of lacunes",
                       has.lacunes = "At least one lacune"))

lapply(varlist, function(L) names(L) %in% colnames(data.UKB.MRIandfactors))

stats_table.withMRI = make_stats_table(data.UKB.MRIandfactors,varlist,type,
                                       force.continuous = c("age","fluid.intelligence"))
stats_table.withMRI = as.data.table(stats_table.withMRI)

#adding pvalues
stats_table.withMRI[, pvalue := ""]
stats_table.withMRI[, zvalue := ""]
for(i in 1:nrow(stats_table.withMRI)){
  varname = stats_table.withMRI[["Variable name"]][i]
  if(varname != ""){
    formula = paste0(varname," ~ is.notch3")
    if(!varname %in% c("age","sex.male")) formula = paste0(formula," + age + sex.male")
    family = ifelse(stats_table.withMRI[["Data displayed"]][i] == "n (%) [N]","binomial",
                    ifelse(stats_table.withMRI[["Data displayed"]][i] == "mean ± st. dev. [N]","gaussian","quasipoisson"))
    glmres = glm(formula,family=family,data=data.UKB.MRIandfactors)
    pval = summary(glmres)$coefficients["is.notch3",4]
    precision = floor(-log(pval)/log(10)) + 2
    stats_table.withMRI[["pvalue"]][i] = as.character(round(pval,precision))
    zval = summary(glmres)$coefficients["is.notch3",3]
    stats_table.withMRI[["zvalue"]][i] = as.character(round(zval,2))
  }
}

View(stats_table.withMRI)

#Separately obtained WMH and lacune quantiles
summary(data.UKB.MRI[is.notch3 == 1,WMH])
summary(data.UKB.MRI[is.notch3 == 0,WMH])
summary(data.UKB.MRI[is.notch3 == 1,nb.lacunes])



### linear regression results with no interactions : Table 2 (A) ###

lmres = lm(BPF ~ sex.male + age + WMH,
           data = data.UKB.MRI[is.notch3 == 1])
tab1 = make_lmres_table(lmres)
lmres = lm(BPF ~ sex.male + age + WMH + nb.lacunes,
           data = data.UKB.MRI[is.notch3 == 1])
tab2 = make_lmres_table(lmres)
lmres = lm(BPF ~ sex.male + age + WMH,
           data = data.UKB.MRI[is.notch3 == 0])
tab3 = make_lmres_table(lmres)
colnames(tab1)[2] = "M1-c"
colnames(tab2)[2] = "M2-c"
colnames(tab3)[2] = "M1-nc"
restab.norf = merge(merge(tab1,tab2,all=TRUE),tab3,all=TRUE)
rownames(restab.norf) = restab.norf$Variable
restab.norf = restab.norf[c('age','sex.male','WMH','nb.lacunes'),]
View(restab.norf)


### regression results : linear terms in the additive model, Table 2 (B) ###

gamrestable = data.table(variable=names(summary(gamres)$p.coeff),
                         estimate=summary(gamres)$p.coeff,
                         std.err=summary(gamres)$se[1:6],
                         pval=summary(gamres)$p.pv,
                         t=summary(gamres)$p.t)
View(gamrestable)




#### ARTICLE FIGURES ####


### bivariate plots (Figure 1) ###


tiff(filename = "plots/WMH BPF Figure 1 16_07.tiff",
    width = 3000, height = 3000, res = 400)
par(mfrow = c(2,2))
par(mar = c(5,5,1.5,1))

plot(data.UKB.MRI[is.notch3 == FALSE, c("age","WMH")],
     pch=ifelse(data.UKB.MRI[is.notch3 == FALSE, sex.male] == 1, 3, 20),
     cex=.5, col="lightgrey", xlab="Age (years)", ylab="WMH volume (%)", las=1)
points(data.UKB.MRI[is.notch3 == TRUE, c("age","WMH")],
       pch=ifelse(data.UKB.MRI[is.notch3 == TRUE, sex.male] == 1, 3, 20),
       cex=1, col="darkred")
mtext("A", side = 3, line = 0, adj = -0.2)

#plot legend
plot(c(0,8),c(0,8),col='white',axes = FALSE,xlab="",ylab="")
points(c(0.5,0.5),c(4,3),col=c("darkred","lightgrey"),pch=20,cex=2)
text(c(2.5,1.9,1.8),c(5,4,3),labels=c("NOTCH3-Cys mutation","present","absent"),pch=20,cex=1)
points(c(6,6),c(4,3),pch=c(20,3),cex=2)
text(c(6,7.2,7),c(5,4,3),labels=c("Sex","female","male"),pch=20,cex=1)


plot(data.UKB.MRI[is.notch3 == FALSE, c("age","BPF")],
     pch=ifelse(data.UKB.MRI[is.notch3 == FALSE, sex.male] == 1, 3, 20),
     cex=.5, col="lightgrey", xlab="Age (years)", ylab="BPF (%)", las=1)
points(data.UKB.MRI[is.notch3 == TRUE, c("age","BPF")],
       pch=ifelse(data.UKB.MRI[is.notch3 == TRUE, sex.male] == 1, 3, 20),
       cex=1, col="darkred")
mtext("B", side = 3, line = 0, adj = -0.2)

plot(data.UKB.MRI[is.notch3 == FALSE, c("WMH","BPF")],
     pch=ifelse(data.UKB.MRI[is.notch3 == FALSE, sex.male] == 1, 3, 20),
     cex=.5, col="lightgrey", xlab="WMH volume (%)", ylab="BPF (%)", las=1)
points(data.UKB.MRI[is.notch3 == TRUE, c("WMH","BPF")],
       pch=ifelse(data.UKB.MRI[is.notch3 == TRUE, sex.male] == 1, 3, 20),
       cex=1, col="darkred")
mtext("C", side = 3, line = 0, adj = -0.2)

dev.off()
par(mfrow = c(1,1)) #back to default parameters



### age bins for age/WMH interaction among non-carriers and for carriers (Figure 2) ###
svg(filename = "plots/WMH BPF Figure 2 16_07.svg",
    width = 6, height = 9)
par(mfrow=c(2,1))

invalue = c("Non-carriers" = 0, "Carriers" = 1)
panel.letter = c("Non-carriers" = "A", "Carriers" = "B")
for(pop in c("Non-carriers", "Carriers")){
  agelim = c(0,seq(53.5,74,5),Inf)
  nagebins = length(agelim) - 1
  count = numeric(nagebins)
  beta_WMH = numeric(nagebins)
  beta_WMH_sd = numeric(nagebins)
  age_bin_center = numeric(nagebins)
  for(k in 1:nagebins){
    data = data.UKB.MRI[age > agelim[k] & age < agelim[k+1] & is.notch3 == invalue[pop]]
    count[k] = nrow(data)
    age_bin_center[k] = mean(data[,age])
    lmres = lm(BPF ~ sex.male + WMH, data = data)
    beta_WMH[k] = summary(lmres)$coefficients['WMH','Estimate']
    beta_WMH_sd[k] = summary(lmres)$coefficients['WMH','Std. Error']
  }
  beta_WMH_inf = beta_WMH - 1.96*beta_WMH_sd
  beta_WMH_sup = beta_WMH + 1.96*beta_WMH_sd
  xlim = c(min(data.UKB.MRI[,age]),max(data.UKB.MRI[,age]))
  #ylim=c(min(beta_WMH_inf), max(beta_WMH_sup))
  ylim = c(-2.5,2.5)
  plot(age_bin_center, beta_WMH, col = 'red', xlim = xlim + c(5,-5), ylim = ylim, las = 1,
       xlab="Mean age in bin (years)", ylab = expression(paste(beta,"_WMH on BPF in bin (% BPF / % WMH)")),
       xaxt = "n", main=pop)
  axis(side = 1, at = round(age_bin_center,1))
  for(k in 1:nagebins){
    points(c(age_bin_center[k], age_bin_center[k]),
           c(beta_WMH_inf[k], beta_WMH_sup[k]),type='l')
    for(betalim in c(beta_WMH_inf[k], beta_WMH_sup[k])) points(age_bin_center[k] + c(-1/2,1/2), c(betalim,betalim), type='l')
  }
  for(k in 2:nagebins) points(c(agelim[k], agelim[k]),ylim,type='l',lty="dotted")
  text(age_bin_center,rep(ylim[2]+0.1*diff(ylim),nagebins),labels=paste0("n = ",count),xpd=TRUE)
  points(xlim,c(0,0),type='l',col='grey')
  mtext(panel.letter[pop], side = 3, line = 1, adj = -0.05)
}
dev.off()
par(mfrow = c(1,1)) #back to default parameters


### prediction curves as functions of WMH (Figure 3) ###
svg(filename = "plots/WMH BPF Figure 3 16_07.svg",
    width = 9, height = 6)

WMHrange = seq(0,4,0.01)
BPFrange = c(80,83.2)
meanWMH = mean(data.UKB.MRI[,WMH])
meanage = mean(data.UKB.MRI[,age])
age1 = 54
age2 = 74
agequantiles = quantile(data.UKB.MRI[,age],c(1,3,5)/6)

datasets = list()
n = length(WMHrange)
for(fixedage in  agequantiles){
  datasets[[paste0("WMHvar.female.",fixedage,"yo.nonotch3")]] = data.table(sex.male = rep(0,n), age = rep(fixedage,n), WMH = WMHrange, is.notch3 = rep(0,n))
  datasets[[paste0("WMHvar.male.",fixedage,"yo.nonotch3")]] = data.table(sex.male = rep(1,n), age = rep(fixedage,n), WMH = WMHrange, is.notch3 = rep(0,n))
  datasets[[paste0("WMHvar.female.",fixedage,"yo.notch3")]] = data.table(sex.male = rep(0,n), age = rep(fixedage,n), WMH = WMHrange, is.notch3 = rep(1,n))
  datasets[[paste0("WMHvar.male.",fixedage,"yo.notch3")]] = data.table(sex.male = rep(1,n), age = rep(fixedage,n), WMH = WMHrange, is.notch3 = rep(1,n))
}

predictions = lapply(datasets, function(datatable) predict(gamres,datatable,se.fit=TRUE))
BPFrange = c(77,85.5)

par(mfrow = c(2,3), mar = c(5,5,2,1))
letterindex = 0
for(sex in c("female","male")) for(fixedage in agequantiles){
  letterindex = letterindex + 1
  pred = predictions[[paste0("WMHvar.",sex,".",fixedage,"yo.notch3")]]
  plot(WMHrange,pred$fit,col='red',type='l',
       xlab='WMH (%)',ylab = 'BPF (%)',ylim = BPFrange, las = 1,
       main = paste0(sex,", ",fixedage," years old"))
  points(WMHrange,pred$fit+1.96*pred$se.fit,col='red',type='l',lty='dotted')
  points(WMHrange,pred$fit-1.96*pred$se.fit,col='red',type='l',lty='dotted')
  pred = predictions[[paste0("WMHvar.",sex,".",fixedage,"yo.nonotch3")]]
  points(WMHrange,pred$fit,col='black',type='l')
  points(WMHrange,pred$fit+1.96*pred$se.fit,col='black',type='l',lty='dotted')
  points(WMHrange,pred$fit-1.96*pred$se.fit,col='black',type='l',lty='dotted')
  mtext(LETTERS[letterindex], side = 3, line = 0, adj = -0.2)
}
dev.off()



#### SUPLEMENTARY TABLES ####


### stats table of comparison with the non-brain MRI population at baseline (Table S1-a) ###

data.UKB[,is.notch3 := 1*(type != "no.notch3")]
data.UKB[,MRI.status := ifelse(has.MRI.full,"full brain MRI","no full brain MRI")]

type = list(varname = "MRI.status",
            types = c("no full brain MRI","full brain MRI"))
filter = list(varname = "is.notch3", value = TRUE, suffix = " (Notch3-Cys)")
varlist = list(Demographics = c(age.inclusion = "Age", sex.male = "Male sex"),
               Risk.factors = c(hypertension.atIncl = "Hypertension",
                                hypercholesterolemia.atIncl = "Hypercholesterolemia",
                                diabetes.atIncl = "Diabetes",
                                tobacco.everoccasionally.atIncl = "Tobacco",
                                alcohol.daily.atIncl = "Daily alcohol"),
               Outcomes = c(stroke.atIncl = "Stroke",
                            fluid.intelligence.atIncl = "Fluid intelligence score"))

lapply(varlist, function(L) names(L) %in% colnames(data.UKB))

filter.notch3 = list(varname = "is.notch3", value = TRUE, suffix = " (Notch3)")
filter.nonotch3 = list(varname = "is.notch3", value = FALSE, suffix = " (non Notch3)")
stats_table.notch3 = make_stats_table(data.UKB,varlist,type,filter.notch3,
                                      force.continuous = c("age.inclusion","fluid.intelligence.atIncl"))
stats_table.nonotch3 = make_stats_table(data.UKB,varlist,type,filter.nonotch3,
                                        force.continuous = c("age.inclusion","fluid.intelligence.atIncl"))
stats_table.notch3 = as.data.table(stats_table.notch3)
stats_table.nonotch3 = as.data.table(stats_table.nonotch3)

stats_table = cbind(stats_table.notch3[,c(1:3,7,6)], pval.notch3="", zval.notch3="",
                    stats_table.nonotch3[,c(7,6)], pval.nonotch3="", zval.nonotch3="")

data.UKB[,has.MRI.full := 1*has.MRI.full]

#adding pvalues
for(i in 1:nrow(stats_table)){
  varname = stats_table[["Variable name"]][i]
  if(varname != "") for(mutgroup in c("notch3","nonotch3")){
    pval.label = paste0("pval.",mutgroup)
    zval.label = paste0("zval.",mutgroup)
    data = data.UKB[is.notch3 == (mutgroup == "notch3")]
    formula = paste0(varname," ~ has.MRI.full")
    if(!varname %in% c("age.inclusion","sex.male")) formula = paste0(formula," + age.inclusion + sex.male")
    family = ifelse(stats_table[["Data displayed"]][i] == "n (%) [N]","binomial","gaussian")
    glmres = glm(formula,family=family,data=data)
    pval = summary(glmres)$coefficients["has.MRI.full",4]
    zval = summary(glmres)$coefficients["has.MRI.full",3]
    precision = floor(-log(pval)/log(10)) + 2
    stats_table[[pval.label]][i] = as.character(round(pval,precision))
    stats_table[[zval.label]][i] = as.character(round(zval,2))
  }
}


### stats table of risk factors and outcomes of carriers vs non-carriers at baseline (Table S1-b) ###

data.UKB[,mut.status := ifelse(type == "no.notch3","NOTCH3-Cys -","NOTCH3-Cys +")]

type = list(varname = "mut.status",
            types = c("NOTCH3-Cys +","NOTCH3-Cys -"))
varlist = list(Demographics = c(age.inclusion = "Age", sex.male = "Male sex"),
               Risk.factors = c(hypertension.atIncl = "Hypertension",
                                hypercholesterolemia.atIncl = "Hypercholesterolemia",
                                diabetes.atIncl = "Diabetes",
                                tobacco.everoccasionally.atIncl = "History of smoking",
                                alcohol.daily.atIncl = "Daily alcohol consumption"),
               Outcomes = c(stroke.atIncl = "Stroke",
                            fluid.intelligence.atIncl = "Fluid intelligence score"))

lapply(varlist, function(L) names(L) %in% colnames(data.UKB))

stats_table.baseline = make_stats_table(data.UKB,varlist,type,
                                        force.continuous = c("age.inclusion","fluid.intelligence.atIncl"))
stats_table.baseline = as.data.table(stats_table.baseline)


#adding pvalues
stats_table.baseline[, pvalue := ""]
stats_table.baseline[, zvalue := ""] 
for(i in 1:nrow(stats_table.baseline)){
  varname = stats_table.baseline[["Variable name"]][i]
  if(varname != ""){
    formula = paste0(varname," ~ mut.status")
    if(!varname %in% c("age.inclusion","sex.male")) formula = paste(formula,"+ age.inclusion + sex.male")
    family = ifelse(stats_table.baseline[["Data displayed"]][i] == "n (%) [N]","binomial",
                    ifelse(stats_table.baseline[["Data displayed"]][i] == "mean ± st. dev. [N]","gaussian","quasipoisson"))
    glmres = glm(formula, family = family, data = data.UKB)
    pval = summary(glmres)$coefficients["mut.statusNOTCH3-Cys +",4]
    zval = summary(glmres)$coefficients["mut.statusNOTCH3-Cys +",3]
    precision = floor(-log(pval)/log(10)) + 2
    stats_table.baseline[["pvalue"]][i] = as.character(round(pval,precision))
    stats_table.baseline[["zvalue"]][i] = as.character(round(zval,2))
  }
}

View(stats_table.baseline)



### correlations with age (Table S3) ###

for(varname in c("WMH","BPF")) for(mutind in 0:1){
  print(paste(varname," ",ifelse(mutind,"carriers","non-carriers")))
  print(confintr::ci_cor(data.UKB.MRI[is.notch3==mutind,c("age",..varname)]))
}



### linear regression results with no interactions adjusting on vascular risk factors (Table S4) ###

lmres = lm(BPF ~ sex.male + age + WMH + hypercholesterolemia + hypertension + diabetes + tobacco + alcohol,
           data = data.UKB.MRIandfactors[is.notch3 == 1])
tab1 = make_lmres_table(lmres)
lmres = lm(BPF ~ sex.male + age + WMH + nb.lacunes + hypercholesterolemia + hypertension + diabetes + tobacco + alcohol,
           data = data.UKB.MRIandfactors[is.notch3 == 1])
tab2 = make_lmres_table(lmres)
lmres = lm(BPF ~ sex.male + age + WMH + hypercholesterolemia + hypertension + diabetes + tobacco + alcohol,
           data = data.UKB.MRIandfactors[is.notch3 == 0])
tab3 = make_lmres_table(lmres)
colnames(tab1)[2] = "Noth3-cys +"
colnames(tab2)[2] = "Noth3-cys + lacune-adjusted"
colnames(tab3)[2] = "Noth3-cys -"
restab.rf = merge(merge(tab1,tab2,all=TRUE),tab3,all=TRUE)
rownames(restab.rf) = restab.rf$Variable
restab.rf = restab.rf[c('age','sex.male','hypercholesterolemia','hypertension','diabetes','tobacco','alcohol','WMH','nb.lacunes'),]
View(restab.rf)




#### SUPLEMENTARY FIGURES ####

### Number of mutation carriers by EGFR domain (Figure S1) ###

Cho.table = read.csv("notch3 data/Cho mutation table.txt",sep=" ",row.names=NULL)
#This is eTable 3 from the supplemental content of Cho 2022, doi:10.1001/jamaneurol.2022.3832

allmut.table = read.csv("notch3 data/all mutations notch3.csv",row.names=1)
#table of NOTCH3-Cys mutations by individual

cn = colnames(allmut.table)
colnames(allmut.table) = paste0("chr19:g.",substr(cn,5,12),
                                substr(cn,14,14),">",substr(cn,16,16))
cn = colnames(allmut.table)
carriers.id = row.names(allmut.table)

n.heteroz = sapply(carriers.id, function(id) sum(unlist(allmut.table[id,]) == 1))
n.homoz = sapply(carriers.id, function(id) sum(unlist(allmut.table[id,]) == 0))
table(n.heteroz)
table(n.homoz)
table(n.heteroz + n.homoz)
id.homoz = carriers.id[n.homoz == 1]

mut.byid = sapply(carriers.id, function(id) cn[unlist(allmut.table[id,]) < 2])

mut.byid.data = data.table(eid = carriers.id, Genomic_change = mut.byid)
mut.byid.data = merge(mut.byid.data, as.data.table(Cho.table)[,1:5], all.x = TRUE)

data.notch3 = merge(mut.byid.data, data.UKB.MRI, by = "eid", all.x = TRUE)
data.notch3[,has.MRI := !is.na(WMH)]

data.notch3.mut = data.notch3[,c(1:6,13)]

data.notch3.mut[,EGFR_domain_mut := as.character(EGFR_domain)]
data.notch3.mut[Protein_change == "p.Arg1231Cys", EGFR_domain_mut := "RC"]
data.notch3.mut[Protein_change == "p.Cys1222Gly", EGFR_domain_mut := "CG"]

EGFR_table.noMRI = table(data.notch3.mut[has.MRI == FALSE,EGFR_domain_mut])
EGFR_table.noMRI = EGFR_table.noMRI[c(1:20,22:31,"RC","CG",32:34)]
xpos = 1:35
names(xpos) = names(EGFR_table.noMRI)

EGFR_table.MRI = table(data.notch3.mut[has.MRI == TRUE, EGFR_domain_mut])

ratio = sum(EGFR_table.noMRI)/sum(EGFR_table.MRI)
par(mar = c(5, 5, 3, 5))
plot(EGFR_table.noMRI,las=1,xlab="EGFr domain (or mutation)",ylab="Number of carriers without MRI",
     ylim=c(0,max(c(EGFR_table.noMRI,ratio*EGFR_table.MRI))),cex.axis=0.7)

for(egfr in names(EGFR_table.MRI)){
  points(xpos[egfr],ratio*EGFR_table.MRI[egfr],pch=20,col='red',xlab="",ylab="",cex=1.5)
}

axis(side=4,at=seq(0,25,5)*ratio,labels=seq(0,25,5),col.axis='red',las=1,cex.axis=0.7)
mtext("Number of carriers with MRI", side = 4, line = 3,col='red')

tablemat = rbind(EGFR_table.noMRI,rep(0,35))
row.names(tablemat) = c("total","with.MRI")
for(egfr in names(EGFR_table.MRI)) tablemat["with.MRI",egfr] = EGFR_table.MRI[egfr]

chisq.test(tablemat)



### prediction curves as functions of age (Figure S2) ###

fixedWMH = 0
agerange = seq(44,84,0.5)
n = length(agerange)
datasets = list()
datasets$agevar.female.nonotch3 = data.table(sex.male = rep(0,n),
                                             age = agerange,
                                             WMH = rep(fixedWMH,n), is.notch3 = rep(0,n))
datasets$agevar.male.nonotch3 = data.table(sex.male = rep(1,n),
                                           age = agerange, WMH = rep(fixedWMH,n), is.notch3 = rep(0,n))
datasets$agevar.female.notch3 = data.table(sex.male = rep(0,n),
                                           age = agerange,
                                           WMH = rep(fixedWMH,n), is.notch3 = rep(1,n))
datasets$agevar.male.notch3 = data.table(sex.male = rep(1,n),
                                         age = agerange,
                                         WMH = rep(fixedWMH,n), is.notch3 = rep(1,n))

predictions = lapply(datasets, function(datatable) predict(gamres,datatable,se.fit=TRUE))

BPFrange = c(74,85)
par(mfrow = c(1,1), mar = c(5,5,2,1))
pred = predictions[[paste0("agevar.female.nonotch3")]]
plot(agerange,pred$fit,col='brown',type='l',
     xlab='Age (years)',ylab = 'BPF (%)',ylim = BPFrange, las = 1,
     main = "Age and sex components of BPF")
points(agerange,pred$fit+1.96*pred$se.fit,col='brown',type='l',lty='dotted')
points(agerange,pred$fit-1.96*pred$se.fit,col='brown',type='l',lty='dotted')
pred = predictions[[paste0("agevar.male.nonotch3")]]
points(agerange,pred$fit,col='darkblue',type='l')
points(agerange,pred$fit+1.96*pred$se.fit,col='darkblue',type='l',lty='dotted')
points(agerange,pred$fit-1.96*pred$se.fit,col='darkblue',type='l',lty='dotted')

legend("topright",c("female","male"),col=c('brown','darkblue'),pch=1)
