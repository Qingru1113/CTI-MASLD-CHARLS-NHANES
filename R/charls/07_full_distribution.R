# ============================================================================
# 07_full_distribution.R
# Role:    Index construction / Sensitivity
# Content: un-winsorised full-distribution rebuild, cohort-specific SD
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


# CHARLS · Full-distribution sensitivity — LOCKED v3
# 审计锁定：dat 5295/589/46028.8, time_years/event/W_bio_weight2/COMM7/STRATA/id
#   dat 组分已缩尾；raw_components 原始列名未缩尾（bmi 极端值 5.389 / 2449.954 保留）
#   height median=1.551 → m；CTI final公式 |diff|=6.22e-15
###############################################################################
options(survey.lonely.psu="adjust",stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(dplyr);library(survey);library(survival)})
OUT<-file.path(getwd(),"full_distribution_CHARLS");dir.create(OUT,showWarnings=FALSE,recursive=TRUE)

## ===== 0. 配置 =====
TIME<-"time_years"; EVENT<-"event"; WCOL<-"W_bio_weight2"
PSU<-"COMM7"; STRA<-"STRATA"
EXPECTED<-list(N=5295,Deaths=589,PY=46028.8)

## ★ 填这里：已发表 CHARLS Model 3 的 12 个 per-1-SD HR，名字必须与 EXP12 完全一致
PRIMARY_HR <- c(
  CTI      = 1.259,   # ← 换成你稿子里的真实值；下面 11 个同理
  CTI_BMI  = 0.970,
  CTI_WC   = 1.156,
  CTI_WHtR = 1.186,
  CTI_ABSI = 1.373,
  CTI_RFM  = 1.224,
  CTI_BRI  = 1.110,
  CTI_LAP  = 0.954,
  CTI_VAI  = 1.101,
  CTI_BFP  = 1.054,
  CTI_CVAI = 1.209,
  CTI_WWI  = 1.354
)
## ↑ 上面这组是我用你 CSV 里 HR_winsorised 占位的，仅示范格式，务必换成已发表值
stopifnot(all(EXP12 %in% names(PRIMARY_HR)))   ## 名字对不上会白跑，先拦住

COV3_OVERRIDE<-NULL
EXP12<-c("CTI","CTI_BMI","CTI_WC","CTI_WHtR","CTI_ABSI","CTI_RFM",
         "CTI_BRI","CTI_LAP","CTI_VAI","CTI_BFP","CTI_CVAI","CTI_WWI")
## ===== 1. 对象 =====
stopifnot(exists("dat",envir=.GlobalEnv));MAIN<-get("dat",envir=.GlobalEnv)
RAW<-NULL
for(nm in c("raw_components","charls"))if(is.null(RAW)&&exists(nm,envir=.GlobalEnv)){
  RAW<-get(nm,envir=.GlobalEnv);cat("[RAW] 采用对象:",nm,"\n")}
stopifnot(!is.null(RAW),all(c(TIME,EVENT,WCOL,PSU,STRA)%in%names(MAIN)))
ID_M<-pick(MAIN,c("id","ID12","ID"),"dat id")
ID_R<-pick(RAW, c("id","ID","ID12"),"raw id")

## ===== 2. ★ 原始列名映射（审计确认的 raw_components 真实名）=======================
CAND<-list(
  crp=c("C-Reactive Protein","crp_mgl","crp"),
  tg =c("Triglycerides","tg_mgdl","triglycerides"),
  glu=c("Glucose","glu_mgdl","glucose"),
  hdl=c("Hdl Cholesterol","hdl"),
  ht =c("身高","height"),
  bmi=c("bmi"),
  wc =c("waist"),
  age=c("age"),
  sex=c("gender","gender_f"))
std<-list()
for(k in names(CAND)){
  h<-intersect(CAND[[k]],names(RAW))
  if(!length(h))stop("raw_components 缺 ",k,"；候选 ",paste(CAND[[k]],collapse="/"))
  std[[k]]<-h[1];cat(sprintf("  %-4s -> %s\n",k,h[1]))
}
r<-RAW[,unique(c(ID_R,unlist(std,use.names=FALSE))),drop=FALSE]
for(k in names(std))names(r)[names(r)==std[[k]]]<-paste0(".",k)
r<-r[!duplicated(r[[ID_R]]),,drop=FALSE]
d<-left_join(MAIN,r,by=setNames(ID_R,ID_M))
## ===== 2'. 回退补丁：raw_components 原始列 NA -> 用 dat 对应值补齐 ================
## 目的：full-distribution 版「只关缩尾开关」，不得因原始列缺失而换人群
FALLBACK <- list(crp="crp_mgl", tg="tg_mgdl", glu="glu_mgdl",
                 bmi="bmi", wc="waist", hdl="hdl", ht="height", age="age")
for (k in names(FALLBACK)) {
  rc <- paste0(".", k); fb <- FALLBACK[[k]]
  if (!(fb %in% names(MAIN))) next
  raw <- num(d[[rc]]); base <- num(MAIN[[fb]])
  nna <- sum(is.na(raw))
  if (nna > 0) cat(sprintf("[回退] .%-4s 原始 NA %3d 行 -> dat$%-10s 补齐\n", k, nna, fb))
  d[[rc]] <- coalesce(raw, base)
}

## 性别可能是 character/factor，单独回退
sx <- d$.sex
fb_sex <- if ("gender" %in% names(MAIN)) MAIN[["gender"]] else MAIN[["gender_f"]]
if (anyNA(sx)) {
  cat(sprintf("[回退] .sex 原始 NA %d 行 -> dat 性别补齐\n", sum(is.na(sx))))
  d$.sex <- ifelse(is.na(sx), as.character(fb_sex), as.character(sx))
}
cat("[回退后] 各原始组分 NA：",
    paste(sprintf("%s=%d", names(FALLBACK),
                  sapply(names(FALLBACK), function(k) sum(is.na(num(d[[paste0(".",k)]]))))),
          collapse=" "), "\n")
stopifnot(nrow(d)==nrow(MAIN))
cat("[回并] N =",nrow(d),"（应 5295）\n")

## 极端值报告：完整分布保留，不删
b<-num(d$.bmi)
cat(sprintf("[full 极端值] bmi<10: %d | bmi>100: %d | min=%.3f max=%.3f（★ 全部保留）\n",
            sum(b<10,na.rm=TRUE),sum(b>100,na.rm=TRUE),min(b,na.rm=TRUE),max(b,na.rm=TRUE)))
for(k in c("crp","tg","glu","bmi","wc","ht"))
  cat(sprintf("  RAW %-4s min=%9.3f p99=%9.3f max=%10.3f\n",k,
              min(num(d[[paste0(".",k)]]),na.rm=TRUE),
              quantile(num(d[[paste0(".",k)]]),.99,na.rm=TRUE),
              max(num(d[[paste0(".",k)]]),na.rm=TRUE)))

## ===== 3. 性别 / 身高（两版各自用本版身高）================================
sx_f<-d$.sex; sx_w<-MAIN[["gender_f"]]
male_f<-if(is.factor(sx_f)||is.character(sx_f))tolower(as.character(sx_f))%in%c("male","m","1") else num(sx_f)==1
male_w<-if(is.factor(sx_w)||is.character(sx_w))tolower(as.character(sx_w))=="male" else num(sx_w)==1
cat(sprintf("[性别] full Male %d | wins Male %d\n",sum(male_f,na.rm=TRUE),sum(male_w,na.rm=TRUE)))
ht_f<-num(d$.ht);ht_w<-num(MAIN[["height"]])
cat(sprintf("[身高] full median=%.3f -> %s | wins median=%.3f -> %s\n",
            median(ht_f,na.rm=TRUE),if(median(ht_f,na.rm=TRUE)<3)"m(*100)"else"cm",
            median(ht_w,na.rm=TRUE),if(median(ht_w,na.rm=TRUE)<3)"m(*100)"else"cm"))

## ===== 4. 协变量候选自适应 =================================================
COVCAND<-list(age=c("age","RIDAGEYR"),sex_cat=c("sex_cat","gender_f","gender"),
              residence=c("residence","resid_rural"),education=c("education","edu_bin","edu_cat2"),
              marital=c("marital","marital_yn","marital_status"),smoking=c("smoking","smoke_yn","smoke_status"),
              drinking=c("drinking","drink_yn","drink_status","past_year_drink"),
              hypertension=c("hypertension","hyperten","hx_hyper"),diabetes=c("diabetes","hx_diab"),
              dyslipid=c("dyslipid","hx_dyslipid"),
              cvd=c("cvd","cvd_hist","hx_heart","heart_disease"))   ## ★ 含 hx_heart
for(k in names(COVCAND)){
  h<-intersect(COVCAND[[k]],names(d))
  if(!length(h))stop("协变量 '",k,"' 缺列；候选 ",paste(COVCAND[[k]],collapse="/"),
                     "\n请填 COV3_OVERRIDE。现有列前 40：",paste(head(names(d),40),collapse=", "))
  cat(sprintf("  cov %-13s -> %s\n",k,h[1]))
  if(h[1]!=k)d[[k]]<-d[[h[1]]]
}
COV3<-if(!is.null(COV3_OVERRIDE))COV3_OVERRIDE else paste(names(COVCAND),collapse=" + ")
cat("[COV3] ",COV3,"\n")

## ===== 5. 两套组分：FULL(raw_components 原始) / WINS(dat 已缩尾) ===================
FULL<-list(crp=num(d$.crp),tg=num(d$.tg),glu=num(d$.glu),bmi=num(d$.bmi),
           wc=num(d$.wc),hdl=num(d$.hdl),ht=ht_f,age=num(d$.age),male=male_f)
WINS<-list(crp=num(MAIN[["crp_mgl"]]),tg=num(MAIN[["tg_mgdl"]]),
           glu=num(MAIN[["glu_mgdl"]]),bmi=num(MAIN[["bmi"]]),
           wc=num(MAIN[["waist"]]),hdl=num(MAIN[["hdl"]]),
           ht=ht_w,age=num(MAIN[["age"]]),male=male_w)
## VAI：优先继承 dat 的主分析列
vsrc<-intersect(c("vai","VAI"),names(MAIN))[1]
if(!is.na(vsrc)){FULL$vai<-num(MAIN[[vsrc]]);WINS$vai<-FULL$vai
cat("[VAI] 继承 dat$",vsrc,"\n",sep="")
}else cat("[VAI] 两版各自现场重算（1.31/1.52 正确系数）\n")

## ===== 6. build12 ========================================================
build12<-function(base,cp,tag){
  crp<-pmax(cp$crp,1e-3);tg<-pmax(cp$tg,1e-6);glu<-pmax(cp$glu,1e-6)
  hdl<-pmax(cp$hdl,1e-6);bmi<-cp$bmi;w<-cp$wc;age<-cp$age
  hcm<-if(median(cp$ht,na.rm=TRUE)<3)cp$ht*100 else cp$ht;hm<-hcm/100;male<-cp$male
  z<-base
  z$CTI<-0.412*log(crp)+log(tg*glu)/2            ## final specification (v3)
  z$CTI_BMI<-z$CTI*bmi; z$CTI_WC<-z$CTI*w; z$CTI_WHtR<-z$CTI*(w/hcm)
  wwi<-w/sqrt(bmi);z$CTI_WWI<-z$CTI*wwi
  absi<-(w/100)/(bmi^(2/3)*sqrt(hm));z$CTI_ABSI<-z$CTI*absi
  rfm<-ifelse(male,64-20*(hcm/w),76-20*(hcm/w));z$CTI_RFM<-z$CTI*rfm
  bri<-364.2-365.5*sqrt((w/100)^2/hm+1);z$CTI_BRI<-z$CTI*bri
  lap<-ifelse(male,(w-102)*(tg/2.28),(w-65)*(tg/2.28));z$CTI_LAP<-z$CTI*lap
  vai_calc <- ifelse(male,
                     (w/(39.68+1.88*bmi))*(tg/1.03)*(1.31/hdl),
                     (w/(36.58+1.89*bmi))*(tg/0.81)*(1.52/hdl))
  vai <- if (!is.null(cp$vai)) coalesce(num(cp$vai), vai_calc) else vai_calc
  z$CTI_VAI<-z$CTI*vai
  bfp<-ifelse(male,1.20*bmi+0.23*age-16.2,1.20*bmi+0.23*age-5.4)
  z$CTI_BFP<-z$CTI*bfp
  cvai<-ifelse(male,-267.93+4.46*w+4.63*bmi+0.78*age,
               -187.32+1.67*w+2.42*bmi+1.12*age)
  z$CTI_CVAI<-z$CTI*cvai
  for(e in EXP12){x<-num(z[[e]])
  z[[paste0(e,"_sd")]]<-(x-mean(x,na.rm=TRUE))/sd(x,na.rm=TRUE)
  q<-quantile(x,c(.25,.5,.75),na.rm=TRUE,names=FALSE)
  z[[paste0(e,"_Q")]]<-cut(x,c(-Inf,q,Inf),labels=c("Q1","Q2","Q3","Q4"),include.lowest=TRUE)}
  cat(sprintf("[%s] CTI mean=%.3f SD=%.3f range %.3f–%.3f | 非有限 %d\n",tag,
              mean(z$CTI,na.rm=TRUE),sd(z$CTI,na.rm=TRUE),min(z$CTI,na.rm=TRUE),
              max(z$CTI,na.rm=TRUE),sum(!is.finite(z$CTI))))
  z
}
d_full<-build12(d,FULL,"FULL")
d_wins<-build12(d,WINS,"WINS(primary)")
cat(sprintf("[CTI 复现核对] WINS vs dat$cti max|diff| = %.3g（应≈0）\n",
            max(abs(d_wins$CTI-num(MAIN$cti)),na.rm=TRUE)))

## ===== 7'. 建模域 + 分层审计 ===============================================
cov_terms <- trimws(unlist(strsplit(gsub("factor\\(([^)]*)\\)","\\1",COV3),"\\+")))
stopifnot(all(cov_terms %in% names(d_full)))

## 7.1 全对象锚点：只对「回并后、keep 之前」的 d 校验
anchor <- data.frame(Cohort="CHARLS", Object="dat (pre-keep analytic cohort)",
                     N=nrow(d), Deaths=sum(num(d[[EVENT]])==1, na.rm=TRUE),
                     PersonYears=round(sum(num(d[[TIME]]), na.rm=TRUE), 1))
cat("\n[全对象锚点]\n"); print(anchor, row.names=FALSE)
stopifnot(abs(anchor$N-EXPECTED$N)<1,
          abs(anchor$Deaths-EXPECTED$Deaths)<1,
          abs(anchor$PersonYears-EXPECTED$PY)<2)
cat("[锚点] 5295 / 589 / 46028.8 ✓\n")

## 7.2 两版共用 keep
t<-num(d_full[[TIME]]); e<-num(d_full[[EVENT]]); wv<-num(d_full[[WCOL]])
mc<-unique(c(cov_terms,WCOL,PSU,STRA,paste0(EXP12,"_sd")))
keep<-complete.cases(d_full[,intersect(mc,names(d_full)),drop=FALSE])&
  complete.cases(d_wins[,intersect(mc,names(d_wins)),drop=FALSE])&
  is.finite(t)&t>0&e%in%c(0,1)&is.finite(wv)&wv>0
d_full<-d_full[keep,,drop=FALSE]; d_wins<-d_wins[keep,,drop=FALSE]
d_full$.t<-t[keep]; d_full$.e<-e[keep]
d_wins$.t<-t[keep]; d_wins$.e<-e[keep]

audit<-rbind(
  data.frame(Cohort="CHARLS",Analysis="primary (cohort-specific 1%/99% winsorisation)",
             N=nrow(d_wins),Deaths=sum(d_wins$.e==1),PersonYears=round(sum(d_wins$.t),1)),
  data.frame(Cohort="CHARLS",Analysis="full distribution (raw_components raw)",
             N=nrow(d_full),Deaths=sum(d_full$.e==1),PersonYears=round(sum(d_full$.t),1)))
cat("\n[建模域审计] 只要求两版逐位一致：\n"); print(audit, row.names=FALSE)
stopifnot(audit$N[1]==audit$N[2], audit$Deaths[1]==audit$Deaths[2],
          abs(audit$PersonYears[1]-audit$PersonYears[2])<1)
lost <- anchor$N - audit$N[1]
cat(sprintf("[建模域] 相对全对象减少 %d 行（%.2f%%）；两版共用同一 keep，差异仍只来自缩尾\n",
            lost, 100*lost/anchor$N))

## 7.3 可选：与主分析 Model 3 建模域对齐（填了才校验）
MODEL3_N <- NULL     ## ★ 若主分析 Model 3 本身也 complete.cases 掉人，填它的建模域 N
if (!is.null(MODEL3_N))
  cat(sprintf("[主分析建模域对齐] 本分析 %d vs 主分析 %d -> %s\n",
              audit$N[1], MODEL3_N,
              if (abs(audit$N[1]-MODEL3_N)<1) "一致 ✓" else "★ 不一致，先查 COV3_OVERRIDE"))
## ===== 8. svycoxph ========================================================
extract<-function(m){bad<-c(HR=NA_real_,lo=NA_real_,hi=NA_real_,P=NA_real_)
if(is.null(m))return(bad);cf<-tryCatch(summary(m)$coefficients,error=function(z)NULL)
if(is.null(cf)||!nrow(cf))return(bad)
sc<-grep("robust|^se$|se\\(coef\\)|std",colnames(cf),ignore.case=TRUE,value=TRUE)[1]
bc<-intersect(c("coef","Estimate"),colnames(cf))[1]
if(is.na(sc)||is.na(bc))return(bad)
b<-as.numeric(cf[1,bc]);se<-as.numeric(cf[1,sc])
if(!is.finite(b)||!is.finite(se)||se<=0)return(bad)
c(HR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),P=2*pnorm(-abs(b/se)))}
fit_set<-function(z,term){des<-svydesign(id=as.formula(paste0("~",PSU)),
                                         strata=as.formula(paste0("~",STRA)),weights=as.formula(paste0("~",WCOL)),data=z,nest=TRUE)
f<-as.formula(paste0("Surv(.t,.e) ~ ",term," + ",COV3))
extract(tryCatch(suppressWarnings(svycoxph(f,design=des)),error=function(e)NULL))}
res<-do.call(rbind,lapply(EXP12,function(ex){
  a<-fit_set(d_full,paste0(ex,"_sd"));b<-fit_set(d_wins,paste0(ex,"_sd"))
  hp<-if(!is.null(PRIMARY_HR)&&ex%in%names(PRIMARY_HR))PRIMARY_HR[[ex]] else b["HR"]
  data.frame(Cohort="CHARLS",Exposure=ex,N=audit$N[2],Deaths=audit$Deaths[2],
             HR_full=round(a["HR"],3),CI_low=round(a["lo"],3),CI_high=round(a["hi"],3),P=signif(a["P"],3),
             HR_winsorised=round(b["HR"],3),dHR_pct=if(is.finite(hp))round(100*(a["HR"]-hp)/hp,1) else NA_real_,
             Direction_consistent=if(is.finite(hp))sign(a["HR"]-1)==sign(hp-1) else NA,
             stringsAsFactors=FALSE)}))
## ===== 8. 落盘 =====
write.csv(res,   file.path(OUT,"full_distribution_CHARLS.csv"), row.names=FALSE)
write.csv(audit, file.path(OUT,"full_distribution_CHARLS_audit.csv"), row.names=FALSE)

## ===== 8'. ★ COV3 复现校验（放这里：res 已生成、PRIMARY_HR 已填）=======
if (!is.null(PRIMARY_HR)) {
  hit <- intersect(EXP12, names(PRIMARY_HR))
  cat(sprintf("[COV3 校验] PRIMARY_HR 覆盖 %d/12 个指标\n", length(hit)))
  chk <- res[res$Exposure %in% hit & is.finite(res$HR_winsorised), ]
  pub <- unname(PRIMARY_HR[chk$Exposure])
  dev <- 100*(chk$HR_winsorised - pub)/pub
  cat("\n[COV3 复现校验] WINS 版 vs 已发表 Model 3 HR 偏差(%)：\n")
  print(data.frame(Exposure=chk$Exposure,
                   HR_wins=chk$HR_winsorised,
                   HR_published=round(pub,3),
                   dev_pct=round(dev,1)), row.names=FALSE)
  if (any(abs(dev)>2))
    warning("★ 偏差>2%：COV3 / 权重 / time 与final Model 3 不一致，先别交")
} else {
  cat("[COV3 校验] 未执行（PRIMARY_HR = NULL）：当前只完成 full vs 脚本自算 wins 的内部对拍\n")
}

## ===== 8''. 完成输出 =====
cat("\n[完成]\n")
print(res[,c("Exposure","HR_full","CI_low","CI_high","P","HR_winsorised",
             "dHR_pct","Direction_consistent")], row.names=FALSE)
cat(sprintf("[摘要] 方向一致 %d/12 | |ΔHR| 中位数 %.1f%%\n",
            sum(res$Direction_consistent,na.rm=TRUE),
            median(abs(res$dHR_pct),na.rm=TRUE)))

