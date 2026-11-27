# ============================================================================
# 03_merge_base.R
# Role:    Data import
# Content: SEQN-based merge
# Status:  FINAL
# Source:  frozen analytic script, reorganised by data dependency.
# Note:    package loading, paths, seeds and shared helpers live in R/00_common.R.
# ============================================================================


######2.合并基础数据######
data<-plyr::join_all(list(AGE.data,ALQ.data,BMI.data,BP.data,BPT.data,CVD.data,CAN.data,MAR.data,ALT.data,AST.data,PLT.data,SCR.data,
                          death,DK.data,DM.data,DMT.data,EDU.data,FBG.data,GGT.data,HC.data,HDL.data,HEP.data,WBC.data,HGB.data,
                          HPT.data,HV.data,INS.data,INST.data,LLD.data,PIR.data,PRG.data,
                          RACE.data,SMQ.data,TG.data,WC.data,HbA1c.data,GEN.data,CRP.data,LDL.data,TC.data,WT.data,HT.data,PSU.data,STRA.data,WTSAFYR.data,ALP.data,AL.data,STB.data,
                          UA.data,BUN.data,LYMNO.data,MONO.data,NENO.data),
                     by='SEQN',type='left')

# 删除重复列，每种列名只保留第一列
data <- data[, !duplicated(colnames(data))]

# 查看处理后的列名
print(colnames(data))

