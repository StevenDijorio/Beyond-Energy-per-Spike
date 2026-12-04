* CMOS blocks for the preregistered Phase 2 on-chip benchmark.
* Device lines are D G S E, then model and fin count.
.subckt inv_lo a out vp
Np out a vp vp BSIMCMG_osdi_P nfin=1
Nn out a 0 0 BSIMCMG_osdi_N nfin=3
.ends
.subckt inv_restore a out vp
Np out a vp vp BSIMCMG_osdi_P nfin=2
Nn out a 0 0 BSIMCMG_osdi_N nfin=1
.ends
.subckt receiver a out vp
Xtrip a sense vp inv_lo
Xrestore sense out vp inv_restore
.ends
* Exploratory ratioed stage, recorded separately from the frozen receiver.
.subckt ratio_stage a sensed vp params: fins=1
Np1 up1 0 vp vp BSIMCMG_osdi_P nfin=1
Np2 up2 0 up1 vp BSIMCMG_osdi_P nfin=1
Np3 sensed 0 up2 vp BSIMCMG_osdi_P nfin=1
Nn sensed a 0 0 BSIMCMG_osdi_N nfin={fins}
.ends
.subckt receiver_ratio1 a out vp
Xfront a sense vp ratio_stage fins=1
Xrestore sense out vp inv_restore
.ends
.subckt receiver_ratio2 a out vp
Xfront a sense vp ratio_stage fins=2
Xrestore sense out vp inv_restore
.ends
