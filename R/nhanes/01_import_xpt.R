# ============================================================================
# 01_import_xpt.R
# Role:    Data import
# Content: 8 cycles of public NHANES XPT files
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


####1.获取数据#####
#####1.1癌症患者确定#####
CAN<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN$cycle<-"1999-2000"
CAN.b<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_B.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.b$cycle<-"2001-2002"
CAN.c<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_C.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.c$cycle<-"2003-2004"
CAN.d<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_D.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.d$cycle<-"2005-2006"
CAN.e<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_E.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.e$cycle<-"2007-2008"
CAN.f<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_F.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.f$cycle<-"2009-2010"
CAN.i<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_I.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
CAN.i$cycle<-"2015-2016"
CAN.j<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_J.XPT"))[,c('SEQN','MCQ220','MCQ230A','MCQ230B','MCQ230C')]
CAN.j$cycle<-"2017-2018"
###合并
CAN.data<-dplyr::bind_rows(list(CAN,CAN.b,CAN.c,CAN.d,CAN.e,CAN.f,CAN.i,CAN.j))
#####1.2大量饮酒者确定######
ALQ<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ.XPT"))[,c('SEQN','ALQ130')]
ALQ.b<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_B.XPT"))[,c('SEQN','ALQ130')]
ALQ.c<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_C.XPT"))[,c('SEQN','ALQ130')]
ALQ.d<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_D.XPT"))[,c('SEQN','ALQ130')]
ALQ.e<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_E.XPT"))[,c('SEQN','ALQ130')]
ALQ.f<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_F.XPT"))[,c('SEQN','ALQ130')]
ALQ.i<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_I.XPT"))[,c('SEQN','ALQ130')]
ALQ.j<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_J.XPT"))[,c('SEQN','ALQ130')]
ALQ$cycle<-"1999-2000"
ALQ.b$cycle<-"2001-2002"
ALQ.c$cycle<-"2003-2004"
ALQ.d$cycle<-"2005-2006"
ALQ.e$cycle<-"2007-2008"
ALQ.f$cycle<-"2009-2010"
ALQ.i$cycle<-"2015-2016"
ALQ.j$cycle<-"2017-2018"
ALQ.data<-dplyr::bind_rows(list(ALQ,ALQ.b,ALQ.c,ALQ.d,ALQ.e,ALQ.f,ALQ.i,ALQ.j))

#####1.3病毒性肝炎#####
HV<-read_xpt(file.path(DATA_DIR, "nhanes", "Lab02.XPT"))[,c('SEQN','LBDHBG','LBDHCV','LBXHCR')]
HV.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L02_B.XPT"))[,c('SEQN','LBDHBG','LBDHCV','LBXHCR')]
HV.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L02_C.XPT"))[,c('SEQN','LBDHBG','LBDHCV')]
HV.d1<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPBD_D.XPT"))[,c('SEQN','LBDHBG')]
HV.d2<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPC_D.XPT"))[,c('SEQN','LBDHCV','LBXHCR')]
HV.e1<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPBD_E.XPT"))[,c('SEQN','LBDHBG')]
HV.e2<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPC_E.XPT"))[,c('SEQN','LBDHCV','LBXHCR')]
HV.f1<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPBD_F.XPT"))[,c('SEQN','LBDHBG')]
HV.f2<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPC_F.XPT"))[,c('SEQN','LBDHCV','LBXHCR')]
HV.i1<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPBD_I.XPT"))[,c('SEQN','LBDHBG')]
HV.i2<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPC_I.XPT"))[,c('SEQN','LBXHCR')]
HV.j1<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPBD_J.XPT"))[,c('SEQN','LBDHBG')]
HV.j2<-read_xpt(file.path(DATA_DIR, "nhanes", "HEPC_J.XPT"))[,c('SEQN','LBXHCR','LBDHCI')]
HV$cycle<-"1999-2000"
HV.b$cycle<-"2001-2002"
HV.c$cycle<-"2003-2004"
HV.d1$cycle<-"2005-2006"
HV.d2$cycle<-"2005-2006"
HV.e1$cycle<-"2007-2008"
HV.e2$cycle<-"2007-2008"
HV.f1$cycle<-"2009-2010"
HV.f2$cycle<-"2009-2010"
HV.i1$cycle<-"2015-2016"
HV.i2$cycle<-"2015-2016"
HV.j1$cycle<-"2017-2018"
HV.j2$cycle<-"2017-2018"
HV.data<-dplyr::bind_rows(list(HV,HV.b,HV.c,HV.d1,HV.d2,HV.e1,HV.e2,HV.f1,HV.f2,HV.i1,HV.i2,HV.j1,HV.j2))

####1.4其他肝病#####
####1.4.1“任何非酒精非病毒的肝病”
HEP<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ.XPT"))[,c('SEQN','MCQ160L')]
HEP.b<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_B.XPT"))[,c('SEQN','MCQ160L')]
HEP.c<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_C.XPT"))[,c('SEQN','MCQ160L')]
HEP.d<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_D.XPT"))[,c('SEQN','MCQ160L')]
HEP.e<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_E.XPT"))[,c('SEQN','MCQ160L')]
HEP.f<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_F.XPT"))[,c('SEQN','MCQ160L')]
HEP.i<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_I.XPT"))[,c('SEQN','MCQ160L')]
HEP.j<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_J.XPT"))[,c('SEQN','MCQ160L')]
HEP$cycle<-"1999-2000"
HEP.b$cycle<-"2001-2002"
HEP.c$cycle<-"2003-2004"
HEP.d$cycle<-"2005-2006"
HEP.e$cycle<-"2007-2008"
HEP.f$cycle<-"2009-2010"
HEP.i$cycle<-"2015-2016"
HEP.j$cycle<-"2017-2018"
HEP.data<-dplyr::bind_rows(list(HEP,HEP.b,HEP.c,HEP.d,HEP.e,HEP.f,HEP.i,HEP.j))
####1.4.2肝癌####
HC<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.b<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_B.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.c<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_C.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.d<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_D.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.e<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_E.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.f<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_F.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.i<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_I.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C','MCQ230D')]
HC.j<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_J.XPT"))[,c('SEQN','MCQ230A','MCQ230B','MCQ230C')]
HC$cycle<-"1999-2000"
HC.b$cycle<-"2001-2002"
HC.c$cycle<-"2003-2004"
HC.d$cycle<-"2005-2006"
HC.e$cycle<-"2007-2008"
HC.f$cycle<-"2009-2010"
HC.i$cycle<-"2015-2016"
HC.j$cycle<-"2017-2018"
HC.data<-dplyr::bind_rows(list(HC,HC.b,HC.c,HC.d,HC.e,HC.f,HC.i,HC.j))

####1.5孕妇####
PRG<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','RIDEXPRG')]
PRG.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','RIDEXPRG')]
PRG$cycle<-"1999-2000"
PRG.b$cycle<-"2001-2002"
PRG.c$cycle<-"2003-2004"
PRG.d$cycle<-"2005-2006"
PRG.e$cycle<-"2007-2008"
PRG.f$cycle<-"2009-2010"
PRG.i$cycle<-"2015-2016"
PRG.j$cycle<-"2017-2018"
PRG.data<-dplyr::bind_rows(list(PRG,PRG.b,PRG.c,PRG.d,PRG.e,PRG.f,PRG.i,PRG.j))

####1.6MASLD相关#####
####1.6.1 USFLI #####
####1.6.1.1种族#####
RACE<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','RIDRETH1')]
RACE.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','RIDRETH1')]
RACE.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','RIDRETH1')]
RACE.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','RIDRETH1')]
RACE.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','RIDRETH1')]
RACE.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','RIDRETH1')]
RACE.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','RIDRETH3')]
RACE.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','RIDRETH3')]
RACE$cycle<-"1999-2000"
RACE.b$cycle<-"2001-2002"
RACE.c$cycle<-"2003-2004"
RACE.d$cycle<-"2005-2006"
RACE.e$cycle<-"2007-2008"
RACE.f$cycle<-"2009-2010"
RACE.i$cycle<-"2015-2016"
RACE.j$cycle<-"2017-2018"
RACE.data<-dplyr::bind_rows(list(RACE,RACE.b,RACE.c,RACE.d,RACE.e,RACE.f,RACE.i,RACE.j))
####1.6.1.2 GGT #####
GGT<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSGTSI')]
GGT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSGTSI')]
GGT$cycle<-"1999-2000"
GGT.b$cycle<-"2001-2002"
GGT.c$cycle<-"2003-2004"
GGT.d$cycle<-"2005-2006"
GGT.e$cycle<-"2007-2008"
GGT.f$cycle<-"2009-2010"
GGT.i$cycle<-"2015-2016"
GGT.j$cycle<-"2017-2018"
GGT.data<-dplyr::bind_rows(list(GGT,GGT.b,GGT.c,GGT.d,GGT.e,GGT.f,GGT.i,GGT.j))
####1.6.1.3 空腹胰岛素##
INS<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB10AM.XPT"))[,c('SEQN','LBXINSI')]
INS.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_B.XPT"))[,c('SEQN','LBXINSI')]
INS.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_C.XPT"))[,c('SEQN','LBDINSI')]
INS.d<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_D.XPT"))[,c('SEQN','LBDINSI')]
INS.e<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_E.XPT"))[,c('SEQN','LBDINSI')]
INS.f<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_F.XPT"))[,c('SEQN','LBDINSI')]
INS.i<-read_xpt(file.path(DATA_DIR, "nhanes", "INS_I.XPT"))[,c('SEQN','LBDINSI')]
INS.j<-read_xpt(file.path(DATA_DIR, "nhanes", "INS_J.XPT"))[,c('SEQN','LBDINSI')]
INS$cycle<-"1999-2000"
INS.b$cycle<-"2001-2002"
INS.c$cycle<-"2003-2004"
INS.d$cycle<-"2005-2006"
INS.e$cycle<-"2007-2008"
INS.f$cycle<-"2009-2010"
INS.i$cycle<-"2015-2016"
INS.j$cycle<-"2017-2018"
INS.data<-dplyr::bind_rows(list(INS,INS.b,INS.c,INS.d,INS.e,INS.f,INS.i,INS.j))
####1.6.1.4空腹血糖#####
FBG<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB10AM.XPT"))[,c('SEQN','LBXGLU')]
FBG.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_B.XPT"))[,c('SEQN','LBXGLU')]
FBG.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_C.XPT"))[,c('SEQN','LBXGLU')]
FBG.d<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_D.XPT"))[,c('SEQN','LBXGLU')]
FBG.e<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_E.XPT"))[,c('SEQN','LBXGLU')]
FBG.f<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_F.XPT"))[,c('SEQN','LBXGLU')]
FBG.i<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_I.XPT"))[,c('SEQN','LBXGLU')]
FBG.j<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_J.XPT"))[,c('SEQN','LBXGLU')]
FBG$cycle<-"1999-2000"
FBG.b$cycle<-"2001-2002"
FBG.c$cycle<-"2003-2004"
FBG.d$cycle<-"2005-2006"
FBG.e$cycle<-"2007-2008"
FBG.f$cycle<-"2009-2010"
FBG.i$cycle<-"2015-2016"
FBG.j$cycle<-"2017-2018"
FBG.data<-dplyr::bind_rows(list(FBG,FBG.b,FBG.c,FBG.d,FBG.e,FBG.f,FBG.i,FBG.j))
#####1.6.1.5 年龄#####
AGE<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','RIDAGEYR')]
AGE.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','RIDAGEYR')]
AGE$cycle<-"1999-2000"
AGE.b$cycle<-"2001-2002"
AGE.c$cycle<-"2003-2004"
AGE.d$cycle<-"2005-2006"
AGE.e$cycle<-"2007-2008"
AGE.f$cycle<-"2009-2010"
AGE.i$cycle<-"2015-2016"
AGE.j$cycle<-"2017-2018"
AGE.data<-dplyr::bind_rows(list(AGE,AGE.b,AGE.c,AGE.d,AGE.e,AGE.f,AGE.i,AGE.j))
#####1.6.2 至少一项代谢风险因素####
#####1.6.2.1 HbA1c ####
HbA1c<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB10.XPT"))[,c('SEQN','LBXGH')]
HbA1c.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L10_2_B.XPT"))[,c('SEQN','LB2GH')]
HbA1c.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L10_C.XPT"))[,c('SEQN','LBXGH')]
HbA1c.d<-read_xpt(file.path(DATA_DIR, "nhanes", "GHB_D.XPT"))[,c('SEQN','LBXGH')]
HbA1c.e<-read_xpt(file.path(DATA_DIR, "nhanes", "GHB_E.XPT"))[,c('SEQN','LBXGH')]
HbA1c.f<-read_xpt(file.path(DATA_DIR, "nhanes", "GHB_F.XPT"))[,c('SEQN','LBXGH')]
HbA1c.i<-read_xpt(file.path(DATA_DIR, "nhanes", "GHB_I.XPT"))[,c('SEQN','LBXGH')]
HbA1c.j<-read_xpt(file.path(DATA_DIR, "nhanes", "GHB_J.XPT"))[,c('SEQN','LBXGH')]
HbA1c$cycle<-"1999-2000"
HbA1c.b$cycle<-"2001-2002"
HbA1c.c$cycle<-"2003-2004"
HbA1c.d$cycle<-"2005-2006"
HbA1c.e$cycle<-"2007-2008"
HbA1c.f$cycle<-"2009-2010"
HbA1c.i$cycle<-"2015-2016"
HbA1c.j$cycle<-"2017-2018"
HbA1c.data<-dplyr::bind_rows(list(HbA1c,HbA1c.b,HbA1c.c,HbA1c.d,HbA1c.e,HbA1c.f,HbA1c.i,HbA1c.j))
#####1.6.2.1 性别 #####
GEN<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','RIAGENDR')]
GEN.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','RIAGENDR')]
GEN.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','RIAGENDR')]
GEN.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','RIAGENDR')]
GEN.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','RIAGENDR')]
GEN.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','RIAGENDR')]
GEN.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','RIAGENDR')]
GEN.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','RIAGENDR')]
GEN$cycle<-"1999-2000"
GEN.b$cycle<-"2001-2002"
GEN.c$cycle<-"2003-2004"
GEN.d$cycle<-"2005-2006"
GEN.e$cycle<-"2007-2008"
GEN.f$cycle<-"2009-2010"
GEN.i$cycle<-"2015-2016"
GEN.j$cycle<-"2017-2018"
GEN.data<-dplyr::bind_rows(list(GEN,GEN.b,GEN.c,GEN.d,GEN.e,GEN.f,GEN.i,GEN.j))
#####1.6.2.1 腰围（WC）#####
WC<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX.XPT"))[,c('SEQN','BMXWAIST')]
WC.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_B.XPT"))[,c('SEQN','BMXWAIST')]
WC.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_C.XPT"))[,c('SEQN','BMXWAIST')]
WC.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_D.XPT"))[,c('SEQN','BMXWAIST')]
WC.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_E.XPT"))[,c('SEQN','BMXWAIST')]
WC.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_F.XPT"))[,c('SEQN','BMXWAIST')]
WC.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_I.XPT"))[,c('SEQN','BMXWAIST')]
WC.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_J.XPT"))[,c('SEQN','BMXWAIST')]
WC$cycle<-"1999-2000"
WC.b$cycle<-"2001-2002"
WC.c$cycle<-"2003-2004"
WC.d$cycle<-"2005-2006"
WC.e$cycle<-"2007-2008"
WC.f$cycle<-"2009-2010"
WC.i$cycle<-"2015-2016"
WC.j$cycle<-"2017-2018"
WC.data<-dplyr::bind_rows(list(WC,WC.b,WC.c,WC.d,WC.e,WC.f,WC.i,WC.j))
#####1.6.2.2 BMI ####
BMI<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX.XPT"))[,c('SEQN','BMXBMI')]
BMI.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_B.XPT"))[,c('SEQN','BMXBMI')]
BMI.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_C.XPT"))[,c('SEQN','BMXBMI')]
BMI.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_D.XPT"))[,c('SEQN','BMXBMI')]
BMI.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_E.XPT"))[,c('SEQN','BMXBMI')]
BMI.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_F.XPT"))[,c('SEQN','BMXBMI')]
BMI.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_I.XPT"))[,c('SEQN','BMXBMI')]
BMI.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_J.XPT"))[,c('SEQN','BMXBMI')]
BMI$cycle<-"1999-2000"
BMI.b$cycle<-"2001-2002"
BMI.c$cycle<-"2003-2004"
BMI.d$cycle<-"2005-2006"
BMI.e$cycle<-"2007-2008"
BMI.f$cycle<-"2009-2010"
BMI.i$cycle<-"2015-2016"
BMI.j$cycle<-"2017-2018"
BMI.data<-dplyr::bind_rows(list(BMI,BMI.b,BMI.c,BMI.d,BMI.e,BMI.f,BMI.i,BMI.j))
######1.6.2.3糖尿病治疗####
######1.6.2.3.1胰岛素治疗#####
INST<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ.XPT"))[,c('SEQN','DIQ050')]
INST.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_B.XPT"))[,c('SEQN','DIQ050')]
INST.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_C.XPT"))[,c('SEQN','DIQ050')]
INST.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_D.XPT"))[,c('SEQN','DIQ050')]
INST.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_E.XPT"))[,c('SEQN','DIQ050')]
INST.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_F.XPT"))[,c('SEQN','DIQ050')]
INST.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_I.XPT"))[,c('SEQN','DIQ050')]
INST.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_J.XPT"))[,c('SEQN','DIQ050')]
INST$cycle<-"1999-2000"
INST.b$cycle<-"2001-2002"
INST.c$cycle<-"2003-2004"
INST.d$cycle<-"2005-2006"
INST.e$cycle<-"2007-2008"
INST.f$cycle<-"2009-2010"
INST.i$cycle<-"2015-2016"
INST.j$cycle<-"2017-2018"
INST.data<-dplyr::bind_rows(list(INST,INST.b,INST.c,INST.d,INST.e,INST.f,INST.i,INST.j))
######1.6.2.3.2糖尿病药物治疗#####
DMT<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ.XPT"))[,c('SEQN','DIQ070')]
DMT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_B.XPT"))[,c('SEQN','DIQ070')]
DMT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_C.XPT"))[,c('SEQN','DIQ070')]
DMT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_D.XPT"))[,c('SEQN','DID070')]
DMT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_E.XPT"))[,c('SEQN','DID070')]
DMT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_F.XPT"))[,c('SEQN','DIQ070')]
DMT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_I.XPT"))[,c('SEQN','DIQ070')]
DMT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_J.XPT"))[,c('SEQN','DIQ070')]
DMT$cycle<-"1999-2000"
DMT.b$cycle<-"2001-2002"
DMT.c$cycle<-"2003-2004"
DMT.d$cycle<-"2005-2006"
DMT.e$cycle<-"2007-2008"
DMT.f$cycle<-"2009-2010"
DMT.i$cycle<-"2015-2016"
DMT.j$cycle<-"2017-2018"
DMT.data<-dplyr::bind_rows(list(DMT,DMT.b,DMT.c,DMT.d,DMT.e,DMT.f,DMT.i,DMT.j))
#####1.6.2.3.3 甘油三酯(TG)#####
TG<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB13AM.XPT"))[,c('SEQN','LBXTR')]
TG.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L13AM_B.XPT"))[,c('SEQN','LBXTR')]
TG.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L13AM_C.XPT"))[,c('SEQN','LBXTR')]
TG.d<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_D.XPT"))[,c('SEQN','LBXTR')]
TG.e<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_E.XPT"))[,c('SEQN','LBXTR')]
TG.f<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_F.XPT"))[,c('SEQN','LBXTR')]
TG.i<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_I.XPT"))[,c('SEQN','LBXTR')]
TG.j<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_J.XPT"))[,c('SEQN','LBXTR')]
TG$cycle<-"1999-2000"
TG.b$cycle<-"2001-2002"
TG.c$cycle<-"2003-2004"
TG.d$cycle<-"2005-2006"
TG.e$cycle<-"2007-2008"
TG.f$cycle<-"2009-2010"
TG.i$cycle<-"2015-2016"
TG.j$cycle<-"2017-2018"
TG.data<-dplyr::bind_rows(list(TG,TG.b,TG.c,TG.d,TG.e,TG.f,TG.i,TG.j))
#####1.6.2.3.4 HDL-C ####
HDL<-read_xpt(file.path(DATA_DIR, "nhanes", "Lab13.XPT"))[,c('SEQN','LBDHDL')]
HDL.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L13_b.XPT"))[,c('SEQN','LBDHDL')]
HDL.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L13_c.XPT"))[,c('SEQN','LBXHDD')]
HDL.d<-read_xpt(file.path(DATA_DIR, "nhanes", "HDL_D.XPT"))[,c('SEQN','LBDHDD')]
HDL.e<-read_xpt(file.path(DATA_DIR, "nhanes", "HDL_E.XPT"))[,c('SEQN','LBDHDD')]
HDL.f<-read_xpt(file.path(DATA_DIR, "nhanes", "HDL_F.XPT"))[,c('SEQN','LBDHDD')]
HDL.i<-read_xpt(file.path(DATA_DIR, "nhanes", "HDL_I.XPT"))[,c('SEQN','LBDHDD')]
HDL.j<-read_xpt(file.path(DATA_DIR, "nhanes", "HDL_J.XPT"))[,c('SEQN','LBDHDD')]
HDL$cycle<-"1999-2000"
HDL.b$cycle<-"2001-2002"
HDL.c$cycle<-"2003-2004"
HDL.d$cycle<-"2005-2006"
HDL.e$cycle<-"2007-2008"
HDL.f$cycle<-"2009-2010"
HDL.i$cycle<-"2015-2016"
HDL.j$cycle<-"2017-2018"
HDL.data<-dplyr::bind_rows(list(HDL,HDL.b,HDL.c,HDL.d,HDL.e,HDL.f,HDL.i,HDL.j))
#####1.6.2.3.5 降脂治疗 #####
LLD<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ.XPT"))[,c('SEQN','BPQ090D')]
LLD.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_B.XPT"))[,c('SEQN','BPQ090D')]
LLD.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_C.XPT"))[,c('SEQN','BPQ090D')]
LLD.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_D.XPT"))[,c('SEQN','BPQ090D')]
LLD.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_E.XPT"))[,c('SEQN','BPQ090D')]
LLD.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_F.XPT"))[,c('SEQN','BPQ090D')]
LLD.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_I.XPT"))[,c('SEQN','BPQ090D')]
LLD.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_J.XPT"))[,c('SEQN','BPQ090D')]
LLD$cycle<-"1999-2000"
LLD.b$cycle<-"2001-2002"
LLD.c$cycle<-"2003-2004"
LLD.d$cycle<-"2005-2006"
LLD.e$cycle<-"2007-2008"
LLD.f$cycle<-"2009-2010"
LLD.i$cycle<-"2015-2016"
LLD.j$cycle<-"2017-2018"
LLD.data<-dplyr::bind_rows(list(LLD,LLD.b,LLD.c,LLD.d,LLD.e,LLD.f,LLD.i,LLD.j))
######1.6.2.3.6 收缩压/舒张压（BP）####
BP<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX.XPT"))[,c('SEQN','BPXSAR','BPXDAR')]
BP.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_B.XPT"))[,c('SEQN','BPXSAR','BPXDAR')]
BP.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_C.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_D.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_E.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_F.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_I.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BPX_J.XPT"))[,c('SEQN','BPXSY1','BPXSY2','BPXSY3','BPXSY4','BPXDI1','BPXDI2','BPXDI3','BPXDI4')]
BP$cycle<-"1999-2000"
BP.b$cycle<-"2001-2002"
BP.c$cycle<-"2003-2004"
BP.d$cycle<-"2005-2006"
BP.e$cycle<-"2007-2008"
BP.f$cycle<-"2009-2010"
BP.i$cycle<-"2015-2016"
BP.j$cycle<-"2017-2018"
BP.data<-dplyr::bind_rows(list(BP,BP.b,BP.c,BP.d,BP.e,BP.f,BP.i,BP.j))
######1.6.2.3.7 高血压治疗（服用高血压药）####
BPT<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ.XPT"))[,c('SEQN','BPQ050A')]
BPT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_B.XPT"))[,c('SEQN','BPQ050A')]
BPT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_C.XPT"))[,c('SEQN','BPQ050A')]
BPT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_D.XPT"))[,c('SEQN','BPQ050A')]
BPT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_E.XPT"))[,c('SEQN','BPQ050A')]
BPT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_F.XPT"))[,c('SEQN','BPQ050A')]
BPT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_I.XPT"))[,c('SEQN','BPQ050A')]
BPT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_J.XPT"))[,c('SEQN','BPQ050A')]
BPT$cycle<-"1999-2000"
BPT.b$cycle<-"2001-2002"
BPT.c$cycle<-"2003-2004"
BPT.d$cycle<-"2005-2006"
BPT.e$cycle<-"2007-2008"
BPT.f$cycle<-"2009-2010"
BPT.i$cycle<-"2015-2016"
BPT.j$cycle<-"2017-2018"
BPT.data<-dplyr::bind_rows(list(BPT,BPT.b,BPT.c,BPT.d,BPT.e,BPT.f,BPT.i,BPT.j))
#######1.8 协变量 #####
#####1.8.1 教育水平 #####
EDU<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','DMDEDUC2')]
EDU.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','DMDEDUC2')]
EDU$cycle<-"1999-2000"
EDU.b$cycle<-"2001-2002"
EDU.c$cycle<-"2003-2004"
EDU.d$cycle<-"2005-2006"
EDU.e$cycle<-"2007-2008"
EDU.f$cycle<-"2009-2010"
EDU.i$cycle<-"2015-2016"
EDU.j$cycle<-"2017-2018"
EDU.data<-dplyr::bind_rows(list(EDU,EDU.b,EDU.c,EDU.d,EDU.e,EDU.f,EDU.i,EDU.j))
######1.8.2 家庭贫困收入比(PIR) #######
PIR<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','INDFMPIR')]
PIR.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','INDFMPIR')]
PIR.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','INDFMPIR')]
PIR.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','INDFMPIR')]
PIR.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','INDFMPIR')]
PIR.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','INDFMPIR')]
PIR.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','INDFMPIR')]
PIR.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','INDFMPIR')]
PIR$cycle<-"1999-2000"
PIR.b$cycle<-"2001-2002"
PIR.c$cycle<-"2003-2004"
PIR.d$cycle<-"2005-2006"
PIR.e$cycle<-"2007-2008"
PIR.f$cycle<-"2009-2010"
PIR.i$cycle<-"2015-2016"
PIR.j$cycle<-"2017-2018"
PIR.data<-dplyr::bind_rows(list(PIR,PIR.b,PIR.c,PIR.d,PIR.e,PIR.f,PIR.i,PIR.j))
######1.8.3 婚姻状况 #####
MAR<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','DMDMARTL')]
MAR.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','DMDMARTL')]
MAR.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','DMDMARTL')]
MAR.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','DMDMARTL')]
MAR.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','DMDMARTL')]
MAR.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','DMDMARTL')]
MAR.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','DMDMARTL')]
MAR.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','DMDMARTL')]
MAR$cycle<-"1999-2000"
MAR.b$cycle<-"2001-2002"
MAR.c$cycle<-"2003-2004"
MAR.d$cycle<-"2005-2006"
MAR.e$cycle<-"2007-2008"
MAR.f$cycle<-"2009-2010"
MAR.i$cycle<-"2015-2016"
MAR.j$cycle<-"2017-2018"
MAR.data<-dplyr::bind_rows(list(MAR,MAR.b,MAR.c,MAR.d,MAR.e,MAR.f,MAR.i,MAR.j))
######1.8.4 吸烟状况 ######
SMQ<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.b<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_B.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.c<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_C.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.d<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_D.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.e<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_E.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.f<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_F.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.i<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_I.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ.j<-read_xpt(file.path(DATA_DIR, "nhanes", "SMQ_J.XPT"))[,c('SEQN','SMQ020','SMQ040')]
SMQ$cycle<-"1999-2000"
SMQ.b$cycle<-"2001-2002"
SMQ.c$cycle<-"2003-2004"
SMQ.d$cycle<-"2005-2006"
SMQ.e$cycle<-"2007-2008"
SMQ.f$cycle<-"2009-2010"
SMQ.i$cycle<-"2015-2016"
SMQ.j$cycle<-"2017-2018"
SMQ.data<-dplyr::bind_rows(list(SMQ,SMQ.b,SMQ.c,SMQ.d,SMQ.e,SMQ.f,SMQ.i,SMQ.j))
#######1.8.5 饮酒状况 ######
DK<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.b<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_B.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.c<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_C.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.d<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_D.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.e<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_E.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.f<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_F.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.i<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_I.XPT"))[,c('SEQN','ALQ110','ALQ120Q')]
DK.j<-read_xpt(file.path(DATA_DIR, "nhanes", "ALQ_J.XPT"))[,c('SEQN','ALQ111','ALQ121')]
DK$cycle<-"1999-2000"
DK.b$cycle<-"2001-2002"
DK.c$cycle<-"2003-2004"
DK.d$cycle<-"2005-2006"
DK.e$cycle<-"2007-2008"
DK.f$cycle<-"2009-2010"
DK.i$cycle<-"2015-2016"
DK.j$cycle<-"2017-2018"
DK.data<-dplyr::bind_rows(list(DK,DK.b,DK.c,DK.d,DK.e,DK.f,DK.i,DK.j))
#######1.8.6 体力活动（PA）（还需计算MET分数） #######
PA<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ.XPT"))[,c('SEQN','PAD080','PAD160','PAD460','PAD120')]
PA.b<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_B.XPT"))[,c('SEQN','PAD080','PAD160','PAD460','PAD120')]
PA.c<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_C.XPT"))[,c('SEQN','PAD080','PAD160','PAD460','PAD120')]
PA.d<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_D.XPT"))[,c('SEQN','PAD080','PAD160','PAD460','PAD120')]
PA.e<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_E.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA.f<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_F.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA.g<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_G.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA.h<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_H.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA.i<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_I.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA.j<-read_xpt(file.path(DATA_DIR, "nhanes", "PAQ_J.XPT"))[,c('SEQN','PAD615','PAD630','PAD645','PAQ610','PAQ625','PAQ640','PAD660','PAQ655','PAQ670','PAD675')]
PA$cycle<-"1999-2000"
PA.b$cycle<-"2001-2002"
PA.c$cycle<-"2003-2004"
PA.d$cycle<-"2005-2006"
PA.e$cycle<-"2007-2008"
PA.f$cycle<-"2009-2010"
PA.g$cycle<-"2011-2012"
PA.h$cycle<-"2013-2014"
PA.i$cycle<-"2015-2016"
PA.j$cycle<-"2017-2018"
PA.data<-dplyr::bind_rows(list(PA,PA.b,PA.c,PA.d,PA.e,PA.f,PA.g,PA.h,PA.i,PA.j))
######1.8.7 心血管疾病史 #######
CVD<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.b<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_B.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.c<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_C.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.d<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_D.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.e<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_E.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.f<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_F.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.i<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_I.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD.j<-read_xpt(file.path(DATA_DIR, "nhanes", "MCQ_J.XPT"))[,c('SEQN','MCQ160B','MCQ160C','MCQ160D','MCQ160E','MCQ160F')]
CVD$cycle<-"1999-2000"
CVD.b$cycle<-"2001-2002"
CVD.c$cycle<-"2003-2004"
CVD.d$cycle<-"2005-2006"
CVD.e$cycle<-"2007-2008"
CVD.f$cycle<-"2009-2010"
CVD.i$cycle<-"2015-2016"
CVD.j$cycle<-"2017-2018"
CVD.data<-dplyr::bind_rows(list(CVD,CVD.b,CVD.c,CVD.d,CVD.e,CVD.f,CVD.i,CVD.j))
#######1.8.8 糖尿病史 #######
DM<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ.XPT"))[,c('SEQN','DIQ010')]
DM.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_B.XPT"))[,c('SEQN','DIQ010')]
DM.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_C.XPT"))[,c('SEQN','DIQ010')]
DM.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_D.XPT"))[,c('SEQN','DIQ010')]
DM.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_E.XPT"))[,c('SEQN','DIQ010')]
DM.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_F.XPT"))[,c('SEQN','DIQ010')]
DM.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_I.XPT"))[,c('SEQN','DIQ010')]
DM.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DIQ_J.XPT"))[,c('SEQN','DIQ010')]
DM$cycle<-"1999-2000"
DM.b$cycle<-"2001-2002"
DM.c$cycle<-"2003-2004"
DM.d$cycle<-"2005-2006"
DM.e$cycle<-"2007-2008"
DM.f$cycle<-"2009-2010"
DM.i$cycle<-"2015-2016"
DM.j$cycle<-"2017-2018"
DM.data<-dplyr::bind_rows(list(DM,DM.b,DM.c,DM.d,DM.e,DM.f,DM.i,DM.j))
######1.8.9 高血压史 ######
HPT<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ.XPT"))[,c('SEQN','BPQ020')]
HPT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_B.XPT"))[,c('SEQN','BPQ020')]
HPT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_C.XPT"))[,c('SEQN','BPQ020')]
HPT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_D.XPT"))[,c('SEQN','BPQ020')]
HPT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_E.XPT"))[,c('SEQN','BPQ020')]
HPT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_F.XPT"))[,c('SEQN','BPQ020')]
HPT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_I.XPT"))[,c('SEQN','BPQ020')]
HPT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BPQ_J.XPT"))[,c('SEQN','BPQ020')]
HPT$cycle<-"1999-2000"
HPT.b$cycle<-"2001-2002"
HPT.c$cycle<-"2003-2004"
HPT.d$cycle<-"2005-2006"
HPT.e$cycle<-"2007-2008"
HPT.f$cycle<-"2009-2010"
HPT.i$cycle<-"2015-2016"
HPT.j$cycle<-"2017-2018"
HPT.data<-dplyr::bind_rows(list(HPT,HPT.b,HPT.c,HPT.d,HPT.e,HPT.f,HPT.i,HPT.j))
########1.8.10 ALT######
ALT<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSATSI')]
ALT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSATSI')]
ALT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSATSI')]
ALT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSATSI')]
ALT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSATSI')]
ALT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSATSI')]
ALT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSATSI')]
ALT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSATSI')]
ALT$cycle<-"1999-2000"
ALT.b$cycle<-"2001-2002"
ALT.c$cycle<-"2003-2004"
ALT.d$cycle<-"2005-2006"
ALT.e$cycle<-"2007-2008"
ALT.f$cycle<-"2009-2010"
ALT.i$cycle<-"2015-2016"
ALT.j$cycle<-"2017-2018"
ALT.data<-dplyr::bind_rows(list(ALT,ALT.b,ALT.c,ALT.d,ALT.e,ALT.f,ALT.i,ALT.j))
######1.8.11 AST ######
AST<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSASSI')]
AST.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSASSI')]
AST.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSASSI')]
AST.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSASSI')]
AST.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSASSI')]
AST.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSASSI')]
AST.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSASSI')]
AST.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSASSI')]
AST$cycle<-"1999-2000"
AST.b$cycle<-"2001-2002"
AST.c$cycle<-"2003-2004"
AST.d$cycle<-"2005-2006"
AST.e$cycle<-"2007-2008"
AST.f$cycle<-"2009-2010"
AST.i$cycle<-"2015-2016"
AST.j$cycle<-"2017-2018"
AST.data<-dplyr::bind_rows(list(AST,AST.b,AST.c,AST.d,AST.e,AST.f,AST.i,AST.j))
########1.8.12 血小板(PLT) #######
PLT<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBXPLTSI')]
PLT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBXPLTSI')]
PLT$cycle<-"1999-2000"
PLT.b$cycle<-"2001-2002"
PLT.c$cycle<-"2003-2004"
PLT.d$cycle<-"2005-2006"
PLT.e$cycle<-"2007-2008"
PLT.f$cycle<-"2009-2010"
PLT.i$cycle<-"2015-2016"
PLT.j$cycle<-"2017-2018"
PLT.data<-dplyr::bind_rows(list(PLT,PLT.b,PLT.c,PLT.d,PLT.e,PLT.f,PLT.i,PLT.j))
##########1.8.14 肌酐 ########
SCR<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSCR')]
SCR.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBDSCR')]
SCR.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSCR')]
SCR.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSCR')]
SCR.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSCR')]
SCR.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSCR')]
SCR.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSCR')]
SCR.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSCR')]
SCR$cycle<-"1999-2000"
SCR.b$cycle<-"2001-2002"
SCR.c$cycle<-"2003-2004"
SCR.d$cycle<-"2005-2006"
SCR.e$cycle<-"2007-2008"
SCR.f$cycle<-"2009-2010"
SCR.i$cycle<-"2015-2016"
SCR.j$cycle<-"2017-2018"
SCR.data<-dplyr::bind_rows(list(SCR,SCR.b,SCR.c,SCR.d,SCR.e,SCR.f,SCR.i,SCR.j))
#######1.8.14 总胆固醇 #####
TC<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSCH')]
TC.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L13_b.XPT"))[,c('SEQN','LBXTC')]
TC.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L13_c.XPT"))[,c('SEQN','LBXTC')]
TC.d<-read_xpt(file.path(DATA_DIR, "nhanes", "TCHOL_D.XPT"))[,c('SEQN','LBXTC')]
TC.e<-read_xpt(file.path(DATA_DIR, "nhanes", "TCHOL_E.XPT"))[,c('SEQN','LBXTC')]
TC.f<-read_xpt(file.path(DATA_DIR, "nhanes", "TCHOL_F.XPT"))[,c('SEQN','LBXTC')]
TC.i<-read_xpt(file.path(DATA_DIR, "nhanes", "TCHOL_I.XPT"))[,c('SEQN','LBXTC')]
TC.j<-read_xpt(file.path(DATA_DIR, "nhanes", "TCHOL_J.XPT"))[,c('SEQN','LBXTC')]
TC$cycle<-"1999-2000"
TC.b$cycle<-"2001-2002"
TC.c$cycle<-"2003-2004"
TC.d$cycle<-"2005-2006"
TC.e$cycle<-"2007-2008"
TC.f$cycle<-"2009-2010"
TC.i$cycle<-"2015-2016"
TC.j$cycle<-"2017-2018"
TC.data<-dplyr::bind_rows(list(TC,TC.b,TC.c,TC.d,TC.e,TC.f,TC.i,TC.j))
##########1.8.15 白细胞计数 #######
WBC<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBXWBCSI')]
WBC.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBXWBCSI')]
WBC$cycle<-"1999-2000"
WBC.b$cycle<-"2001-2002"
WBC.c$cycle<-"2003-2004"
WBC.d$cycle<-"2005-2006"
WBC.e$cycle<-"2007-2008"
WBC.f$cycle<-"2009-2010"
WBC.i$cycle<-"2015-2016"
WBC.j$cycle<-"2017-2018"
WBC.data<-dplyr::bind_rows(list(WBC,WBC.b,WBC.c,WBC.d,WBC.e,WBC.f,WBC.i,WBC.j))
#########1.8.16 血红蛋白 #######
HGB<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBXHGB')]
HGB.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBXHGB')]
HGB.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBXHGB')]
HGB.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBXHGB')]
HGB.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBXHGB')]
HGB.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBXHGB')]
HGB.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBXHGB')]
HGB.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBXHGB')]
HGB$cycle<-"1999-2000"
HGB.b$cycle<-"2001-2002"
HGB.c$cycle<-"2003-2004"
HGB.d$cycle<-"2005-2006"
HGB.e$cycle<-"2007-2008"
HGB.f$cycle<-"2009-2010"
HGB.i$cycle<-"2015-2016"
HGB.j$cycle<-"2017-2018"
HGB.data<-dplyr::bind_rows(list(HGB,HGB.b,HGB.c,HGB.d,HGB.e,HGB.f,HGB.i,HGB.j))
########1.8.18 LDL #########
LDL<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB13AM.XPT"))[,c('SEQN','LBDLDL')]
LDL.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L13AM_B.XPT"))[,c('SEQN','LBDLDL')]
LDL.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L13AM_C.XPT"))[,c('SEQN','LBDLDL')]
LDL.d<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_D.XPT"))[,c('SEQN','LBDLDL')]
LDL.e<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_E.XPT"))[,c('SEQN','LBDLDL')]
LDL.f<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_F.XPT"))[,c('SEQN','LBDLDL')]
LDL.i<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_I.XPT"))[,c('SEQN','LBDLDL')]
LDL.j<-read_xpt(file.path(DATA_DIR, "nhanes", "TRIGLY_J.XPT"))[,c('SEQN','LBDLDL')]
LDL$cycle<-"1999-2000"
LDL.b$cycle<-"2001-2002"
LDL.c$cycle<-"2003-2004"
LDL.d$cycle<-"2005-2006"
LDL.e$cycle<-"2007-2008"
LDL.f$cycle<-"2009-2010"
LDL.i$cycle<-"2015-2016"
LDL.j$cycle<-"2017-2018"
LDL.data<-dplyr::bind_rows(list(LDL,LDL.b,LDL.c,LDL.d,LDL.e,LDL.f,LDL.i,LDL.j))
######1.8.19 CRP######
CRP<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB11.XPT"))[,c('SEQN','LBXCRP')]
CRP.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L11_B.XPT"))[,c('SEQN','LBXCRP')]
CRP.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L11_C.XPT"))[,c('SEQN','LBXCRP')]
CRP.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CRP_D.XPT"))[,c('SEQN','LBXCRP')]
CRP.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CRP_E.XPT"))[,c('SEQN','LBXCRP')]
CRP.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CRP_F.XPT"))[,c('SEQN','LBXCRP')]
CRP.i<-read_xpt(file.path(DATA_DIR, "nhanes", "HSCRP_I.XPT"))[,c('SEQN','LBXHSCRP')]
CRP.j<-read_xpt(file.path(DATA_DIR, "nhanes", "HSCRP_J.XPT"))[,c('SEQN','LBXHSCRP')]
CRP$cycle<-"1999-2000"
CRP.b$cycle<-"2001-2002"
CRP.c$cycle<-"2003-2004"
CRP.d$cycle<-"2005-2006"
CRP.e$cycle<-"2007-2008"
CRP.f$cycle<-"2009-2010"
CRP.i$cycle<-"2015-2016"
CRP.j$cycle<-"2017-2018"
CRP.data<-dplyr::bind_rows(list(CRP,CRP.b,CRP.c,CRP.d,CRP.e,CRP.f,CRP.i,CRP.j))
######1.8.20 身高 ######
HT<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX.XPT"))[,c('SEQN','BMXHT')]
HT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_B.XPT"))[,c('SEQN','BMXHT')]
HT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_C.XPT"))[,c('SEQN','BMXHT')]
HT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_D.XPT"))[,c('SEQN','BMXHT')]
HT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_E.XPT"))[,c('SEQN','BMXHT')]
HT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_F.XPT"))[,c('SEQN','BMXHT')]
HT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_I.XPT"))[,c('SEQN','BMXHT')]
HT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_J.XPT"))[,c('SEQN','BMXHT')]
HT$cycle<-"1999-2000"
HT.b$cycle<-"2001-2002"
HT.c$cycle<-"2003-2004"
HT.d$cycle<-"2005-2006"
HT.e$cycle<-"2007-2008"
HT.f$cycle<-"2009-2010"
HT.i$cycle<-"2015-2016"
HT.j$cycle<-"2017-2018"
HT.data<-dplyr::bind_rows(list(HT,HT.b,HT.c,HT.d,HT.e,HT.f,HT.i,HT.j))
######1.8.21 体重 ######
WT<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX.XPT"))[,c('SEQN','BMXWT')]
WT.b<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_B.XPT"))[,c('SEQN','BMXWT')]
WT.c<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_C.XPT"))[,c('SEQN','BMXWT')]
WT.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_D.XPT"))[,c('SEQN','BMXWT')]
WT.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_E.XPT"))[,c('SEQN','BMXWT')]
WT.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_F.XPT"))[,c('SEQN','BMXWT')]
WT.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_I.XPT"))[,c('SEQN','BMXWT')]
WT.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BMX_J.XPT"))[,c('SEQN','BMXWT')]
WT$cycle<-"1999-2000"
WT.b$cycle<-"2001-2002"
WT.c$cycle<-"2003-2004"
WT.d$cycle<-"2005-2006"
WT.e$cycle<-"2007-2008"
WT.f$cycle<-"2009-2010"
WT.i$cycle<-"2015-2016"
WT.j$cycle<-"2017-2018"
WT.data<-dplyr::bind_rows(list(WT,WT.b,WT.c,WT.d,WT.e,WT.f,WT.i,WT.j))
####18.22 ALP碱性磷酸酶 #####
ALP<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBDSAPSI')]
ALP.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSAPSI')]
ALP.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSAPSI')]
ALP$cycle<-"1999-2000"
ALP.b$cycle<-"2001-2002"
ALP.c$cycle<-"2003-2004"
ALP.d$cycle<-"2005-2006"
ALP.e$cycle<-"2007-2008"
ALP.f$cycle<-"2009-2010"
ALP.i$cycle<-"2015-2016"
ALP.j$cycle<-"2017-2018"
ALP.data<-dplyr::bind_rows(list(ALP,ALP.b,ALP.c,ALP.d,ALP.e,ALP.f,ALP.i,ALP.j))
####18.23 AL 白蛋白#####
AL<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSAL')]
AL.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSAL')]
AL.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSAL')]
AL.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSAL')]
AL.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSAL')]
AL.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSAL')]
AL.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSAL')]
AL.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSAL')]
AL$cycle<-"1999-2000"
AL.b$cycle<-"2001-2002"
AL.c$cycle<-"2003-2004"
AL.d$cycle<-"2005-2006"
AL.e$cycle<-"2007-2008"
AL.f$cycle<-"2009-2010"
AL.i$cycle<-"2015-2016"
AL.j$cycle<-"2017-2018"
AL.data<-dplyr::bind_rows(list(AL,AL.b,AL.c,AL.d,AL.e,AL.f,AL.i,AL.j))
####18.24 STB总胆红素 #####
STB<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSTB')]
STB.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBDSTB')]
STB.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSTB')]
STB.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSTB')]
STB.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSTB')]
STB.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSTB')]
STB.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSTB')]
STB.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSTB')]
STB$cycle<-"1999-2000"
STB.b$cycle<-"2001-2002"
STB.c$cycle<-"2003-2004"
STB.d$cycle<-"2005-2006"
STB.e$cycle<-"2007-2008"
STB.f$cycle<-"2009-2010"
STB.i$cycle<-"2015-2016"
STB.j$cycle<-"2017-2018"
STB.data<-dplyr::bind_rows(list(STB,STB.b,STB.c,STB.d,STB.e,STB.f,STB.i,STB.j))
##########18.25 UA 尿酸 ########
UA<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSUA')]
UA.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSUA')]
UA.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSUA')]
UA.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSUA')]
UA.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSUA')]
UA.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSUA')]
UA.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSUA')]
UA.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSUA')]
UA$cycle<-"1999-2000"
UA.b$cycle<-"2001-2002"
UA.c$cycle<-"2003-2004"
UA.d$cycle<-"2005-2006"
UA.e$cycle<-"2007-2008"
UA.f$cycle<-"2009-2010"
UA.i$cycle<-"2015-2016"
UA.j$cycle<-"2017-2018"
UA.data<-dplyr::bind_rows(list(UA,UA.b,UA.c,UA.d,UA.e,UA.f,UA.i,UA.j))
##########18.26 BUN 尿素氮 ########
BUN<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB18.XPT"))[,c('SEQN','LBXSBU')]
BUN.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_B.XPT"))[,c('SEQN','LBXSBU')]
BUN.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L40_C.XPT"))[,c('SEQN','LBXSBU')]
BUN.d<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_D.XPT"))[,c('SEQN','LBXSBU')]
BUN.e<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_E.XPT"))[,c('SEQN','LBXSBU')]
BUN.f<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_F.XPT"))[,c('SEQN','LBXSBU')]
BUN.i<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_I.XPT"))[,c('SEQN','LBXSBU')]
BUN.j<-read_xpt(file.path(DATA_DIR, "nhanes", "BIOPRO_J.XPT"))[,c('SEQN','LBXSBU')]
BUN$cycle<-"1999-2000"
BUN.b$cycle<-"2001-2002"
BUN.c$cycle<-"2003-2004"
BUN.d$cycle<-"2005-2006"
BUN.e$cycle<-"2007-2008"
BUN.f$cycle<-"2009-2010"
BUN.i$cycle<-"2015-2016"
BUN.j$cycle<-"2017-2018"
BUN.data<-dplyr::bind_rows(list(BUN,BUN.b,BUN.c,BUN.d,BUN.e,BUN.f,BUN.i,BUN.j))
##########18.27 淋巴细胞计数 #######
LYMNO<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBDLYMNO')]
LYMNO$cycle<-"1999-2000"
LYMNO.b$cycle<-"2001-2002"
LYMNO.c$cycle<-"2003-2004"
LYMNO.d$cycle<-"2005-2006"
LYMNO.e$cycle<-"2007-2008"
LYMNO.f$cycle<-"2009-2010"
LYMNO.i$cycle<-"2015-2016"
LYMNO.j$cycle<-"2017-2018"
LYMNO.data<-dplyr::bind_rows(list(LYMNO,LYMNO.b,LYMNO.c,LYMNO.d,LYMNO.e,LYMNO.f,LYMNO.i,LYMNO.j))
##########18.27 单核细胞计数 #######
MONO<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBDMONO')]
MONO.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBDMONO')]
MONO.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBDMONO')]
MONO.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBDMONO')]
MONO.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBDMONO')]
MONO.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBDMONO')]
MONO.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBDMONO')]
MONO.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBDMONO')]
MONO$cycle<-"1999-2000"
MONO.b$cycle<-"2001-2002"
MONO.c$cycle<-"2003-2004"
MONO.d$cycle<-"2005-2006"
MONO.e$cycle<-"2007-2008"
MONO.f$cycle<-"2009-2010"
MONO.i$cycle<-"2015-2016"
MONO.j$cycle<-"2017-2018"
MONO.data<-dplyr::bind_rows(list(MONO,MONO.b,MONO.c,MONO.d,MONO.e,MONO.f,MONO.i,MONO.j))
##########18.28 中性粒细胞计数 #######
NENO<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB25.XPT"))[,c('SEQN','LBDNENO')]
NENO.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_B.XPT"))[,c('SEQN','LBDNENO')]
NENO.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L25_C.XPT"))[,c('SEQN','LBDNENO')]
NENO.d<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_D.XPT"))[,c('SEQN','LBDNENO')]
NENO.e<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_E.XPT"))[,c('SEQN','LBDNENO')]
NENO.f<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_F.XPT"))[,c('SEQN','LBDNENO')]
NENO.i<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_I.XPT"))[,c('SEQN','LBDNENO')]
NENO.j<-read_xpt(file.path(DATA_DIR, "nhanes", "CBC_J.XPT"))[,c('SEQN','LBDNENO')]
NENO$cycle<-"1999-2000"
NENO.b$cycle<-"2001-2002"
NENO.c$cycle<-"2003-2004"
NENO.d$cycle<-"2005-2006"
NENO.e$cycle<-"2007-2008"
NENO.f$cycle<-"2009-2010"
NENO.i$cycle<-"2015-2016"
NENO.j$cycle<-"2017-2018"
NENO.data<-dplyr::bind_rows(list(NENO,NENO.b,NENO.c,NENO.d,NENO.e,NENO.f,NENO.i,NENO.j))
##### PSU #####
PSU<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','SDMVPSU')]
PSU.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','SDMVPSU')]
PSU.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','SDMVPSU')]
PSU.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','SDMVPSU')]
PSU.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','SDMVPSU')]
PSU.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','SDMVPSU')]
PSU.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','SDMVPSU')]
PSU.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','SDMVPSU')]
PSU$cycle<-"1999-2000"
PSU.b$cycle<-"2001-2002"
PSU.c$cycle<-"2003-2004"
PSU.d$cycle<-"2005-2006"
PSU.e$cycle<-"2007-2008"
PSU.f$cycle<-"2009-2010"
PSU.i$cycle<-"2015-2016"
PSU.j$cycle<-"2017-2018"
PSU.data<-dplyr::bind_rows(list(PSU,PSU.b,PSU.c,PSU.d,PSU.e,PSU.f,PSU.i,PSU.j))
###### STRA #######
STRA<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.b<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_B.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.c<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_C.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.d<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_D.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.e<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_E.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.f<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_F.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.i<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_I.XPT"))[,c('SEQN','SDMVSTRA')]
STRA.j<-read_xpt(file.path(DATA_DIR, "nhanes", "DEMO_J.XPT"))[,c('SEQN','SDMVSTRA')]
STRA$cycle<-"1999-2000"
STRA.b$cycle<-"2001-2002"
STRA.c$cycle<-"2003-2004"
STRA.d$cycle<-"2005-2006"
STRA.e$cycle<-"2007-2008"
STRA.f$cycle<-"2009-2010"
STRA.i$cycle<-"2015-2016"
STRA.j$cycle<-"2017-2018"
STRA.data<-dplyr::bind_rows(list(STRA,STRA.b,STRA.c,STRA.d,STRA.e,STRA.f,STRA.i,STRA.j))
######权重######
WTSAFYR<-read_xpt(file.path(DATA_DIR, "nhanes", "LAB10AM.XPT"))[,c('SEQN','WTSAF4YR')]
WTSAFYR.b<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_B.XPT"))[,c('SEQN','WTSAF4YR')]
WTSAFYR.c<-read_xpt(file.path(DATA_DIR, "nhanes", "L10AM_C.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR.d<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_D.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR.e<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_E.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR.f<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_F.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR.i<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_I.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR.j<-read_xpt(file.path(DATA_DIR, "nhanes", "GLU_J.XPT"))[,c('SEQN','WTSAF2YR')]
WTSAFYR$cycle<-"1999-2000"
WTSAFYR.b$cycle<-"2001-2002"
WTSAFYR.c$cycle<-"2003-2004"
WTSAFYR.d$cycle<-"2005-2006"
WTSAFYR.e$cycle<-"2007-2008"
WTSAFYR.f$cycle<-"2009-2010"
WTSAFYR.i$cycle<-"2015-2016"
WTSAFYR.j$cycle<-"2017-2018"
WTSAFYR.data<-dplyr::bind_rows(list(WTSAFYR,WTSAFYR.b,WTSAFYR.c,WTSAFYR.d,WTSAFYR.e,WTSAFYR.f,WTSAFYR.i,WTSAFYR.j))
######空腹时长#####
PHAFSTHR<-read_xpt(file.path(DATA_DIR, "nhanes", "PH.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.b<-read_xpt(file.path(DATA_DIR, "nhanes", "PH_B.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.c<-read_xpt(file.path(DATA_DIR, "nhanes", "PH_C.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.d<-read_xpt(file.path(DATA_DIR, "nhanes", "FASTQX_D.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.e<-read_xpt(file.path(DATA_DIR, "nhanes", "FASTQX_E.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.f<-read_xpt(file.path(DATA_DIR, "nhanes", "FASTQX_F.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.i<-read_xpt(file.path(DATA_DIR, "nhanes", "FASTQX_I.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR.j<-read_xpt(file.path(DATA_DIR, "nhanes", "FASTQX_J.XPT"))[,c('SEQN','PHAFSTHR')]
PHAFSTHR$cycle<-"1999-2000"
PHAFSTHR.b$cycle<-"2001-2002"
PHAFSTHR.c$cycle<-"2003-2004"
PHAFSTHR.d$cycle<-"2005-2006"
PHAFSTHR.e$cycle<-"2007-2008"
PHAFSTHR.f$cycle<-"2009-2010"
PHAFSTHR.i$cycle<-"2015-2016"
PHAFSTHR.j$cycle<-"2017-2018"
PHAFSTHR.data<-dplyr::bind_rows(list(PHAFSTHR,PHAFSTHR.b,PHAFSTHR.c,PHAFSTHR.d,PHAFSTHR.e,PHAFSTHR.f,PHAFSTHR.i,PHAFSTHR.j))
#######CAP#######
CAP.j<-read_xpt(file.path(DATA_DIR, "nhanes", "LUX_J.XPT"))[,c('SEQN','LUXCAPM')]
CAP.j$cycle<-"2017-2018"
CAP.data<-dplyr::bind_rows(list(CAP.j))

