!
! Mechanism Model File for Catref
! Original - Ajay Lakshmanan 07/07/99
! Updated  - Ajay Lakshmanan 10/06/99
!            1) changed Reaction 12: NP62RINGC:  NP6 <=> 6N6  + H2   :USER2
!               to                   6N6 + H2 => NP6
!            2) switched reactions 78 and 79 to keep the order of the
!               paraffin hydrocracking reactions consistent.
!            3) changed Ring Closure activity Activity(*RINGC)    = Catact, acid, metal, Ringcl
!               to                            Activity(*RINGC)    = Catact, Ringcl
!               changed Ring Expan.  activity Activity(*RINGEX)    = Catact, acid, metal, Ringexp
!               to                            Activity(*RINGEX)    = Catact, Ringexp
!            4) Put in separate Isom. activities for SBP, MBP, and IP.
!            5) Changed Reaction 67: to include the group (5N5 +P4)
!                         5N9Hydrogde: 5N9 + H2 => ( 5N8  + P1 ) , ( 5N7  + P2 ) ,
!                                                  ( 5N6  + P3 ) , ( 5N5  + P4)
!            6) Changed the Reaction Driving Force Unit  to kg/cm2 ( It used to be Bar.)
! Updated  - Ajay Lakshmanan 08/08/2000
!            1) Added 1 new component to incorporate the coke make calculations:
!               Coke            ! Coke
!            2) Added 3 new reactions to incorporate the coke make calculations (PToCoke, NToCOke, AToCoke)
!            3) Added several new activities for the coke make calculations (*Cok*)
!            4) Added 6 new polymerization reactions for the conversion of A7 and A8 to A10-A12 (*Poly*)
!               pressure in RT-Opt/ Aspen Plus and a new activity factor - Poly.
!            5) Added several new Discretized variables and equations ( DGV 4-9) and Nondiscretized
!               variables (NDGV 23 & 27-39) to facilitate the coke make and polymerization calculations

Model type = Kinetic

!  Define Reactor Components
Reactor components = H2      ,       ! Hydrogen
                     P1      ,       ! Methane
                     P2      ,       ! Ethane
                     P3      ,       ! Propane
                     P4      ,       ! Butanes
                     P5      ,       ! Pentanes
                     5N5     ,       ! Cyclopentane
                     MBP6    ,       ! Mult_Branched_P6
                     SBP6    ,       ! Sing_Branched_P6
                     NP6     ,       ! Normal_P6
                     5N6     ,       ! 5_Napthene6
                     A6      ,       ! C6_aromatics
                     6N6     ,       ! 6_Napthene6
                     MBP7    ,       ! Mult_Branched_P7
                     SBP7    ,       ! Sing_Branched_P7
                     NP7     ,       ! Normal_P7
                     5N7     ,       ! 5_Napthene7
                     A7      ,       ! C7_aromatics
                     6N7     ,       ! 6_Napthene7
                     MBP8    ,       ! Mult_Branched_P8
                     SBP8    ,       ! Sing_Branched_P8
                     NP8     ,       ! Normal_P8
                     5N8     ,       ! 5_Napthene8
                     A8      ,       ! C8_aromatics
                     6N8     ,       ! 6_Napthene8
                     IP9     ,       ! Isoparafin9
                     NP9     ,       ! Normal_P9
                     5N9     ,       ! 5_Napthene9
                     A9      ,       ! C9_aromatics
                     6N9     ,       ! 6_Napthene9
                     IP10    ,       ! Isoparafin10
                     NP10    ,       ! Normal_P10
                     5N10    ,       ! 5_Napthene10
                     A10     ,       ! C10_aromatics
                     6N10    ,       ! 6_Napthene10
                     IP11    ,       ! Isoparafin11
                     NP11    ,       ! Normal_P11
                     5N11    ,       ! 5_Napthene11
                     A11     ,       ! C11_aromatics
                     6N11    ,       ! 6_Napthene11
                     P12     ,       ! C12_Paraffin
                     N12     ,       ! C12_Naphthene
                     A12     ,       ! C12_Aromatics
                     P13     ,       ! C13_Paraffin
                     N13     ,       ! C13_Naphthene
                     A13     ,       ! C13_Aromatics
                     P14     ,       ! C14_Paraffin
                     N14     ,       ! C14_Naphthene
                     A14     ,       ! C14_Aromatics
		     Coke            ! Coke


Microscopic Reversibility = Yes
!
!
!Reaction Driving Force Unit  = Bar, kg/cm2

Reaction Driving Force Unit  = Pa
Rate Constant Time Scale = H

!Reaction Rate Variables = None

!Reaction Coefficient Variables   = None

!Reaction Driving Force Variable = None

! Define User Kinetic Class
!User Kinetic Class Number = 7

user discretized global variables = 8
user DGV name(1)  = 'ACT_DISTN'
user DGV value(1) =  1.0
user DGV name(2)  = 'Inv_P_H2_Ads_Ac'
user DGV value(2) =  1.0
user DGV name(3)  = 'Inv_Ads_Me'
user DGV value(3) =  1.0
user DGV name(4)  = 'ParSum'
user DGV value(4) =  1.0
user DGV name(5)  = 'NapSum'
user DGV value(5) =  1.0
user DGV name(6)  = 'AroSum'
user DGV value(6) =  1.0
user DGV name(7)  = 'ElemHC'
user DGV value(7) =  1.0
user DGV name(8)  = 'H2HC'
user DGV value(8) =  1.0

user discretized global equations = 8
user DGE name(1)  = 'ACT_DISTN'
user DGE name(2)  = 'Inv_P_H2_Ads_Ac'
user DGE name(3)  = 'Inv_Ads_Me'
user DGE name(4)  = 'ParSum'
user DGE name(5)  = 'NapSum'
user DGE name(6)  = 'AroSum'
user DGE name(7)  = 'ElemHC'
user DGE name(8)  = 'H2HC'

user Nondiscretized global variables = 40
user NDGV name(1)   = 'ADS_AC_H2'
user NDGV value(1)  =  0.0
user NDGV name(2)   = 'ADS_AC_C6M'
user NDGV value(2)  =  0.0
user NDGV name(3)   = 'ADS_AC_PAR'
user NDGV value(3)  =  0.0
user NDGV name(4)   = 'ADS_AC_NAP'
user NDGV value(4)  =  0.0
user NDGV name(5)   = 'ADS_AC_ARO'
user NDGV value(5)  =  0.0
user NDGV name(6)   = 'ADS_ME_PAR'
user NDGV value(6)  =  0.0
user NDGV name(7)   = 'ADS_ME_NAP'
user NDGV value(7)  =  0.0
user NDGV name(8)   = 'ADS_ME_ARO'
user NDGV value(8)  =  0.0
user NDGV name(9)   = 'P_MULT_EXPON_ISO'
user NDGV value(9)  =  0.37
user NDGV name(10)  = 'P_MULT_EXPON_RIN'
user NDGV value(10) = -0.70
user NDGV name(11)  = 'P_MULT_EXPON_HC'
user NDGV value(11) = +0.50
user NDGV name(12)  = 'P_MULT_EXPON_HG'
user NDGV value(12) = +0.433
user NDGV name(13)  = 'P_MULT_EXPON_DEH'
user NDGV value(13) = +0.02
user NDGV name(14)  = 'P_REF'
user NDGV value(14) =  1
user NDGV name(15)  = 'PP_ISOM_FACT'
user NDGV value(15) = -1.0
user NDGV name(16)  = 'PP_RINGCL_FACT'
user NDGV value(16) = -1.0
user NDGV name(17)  = 'PP_RINGOP_FACT'
user NDGV value(17) = -2.0
user NDGV name(18)  = 'PP_RINGEX_FACT'
user NDGV value(18) = -1.0
user NDGV name(19)  = 'PP_DEH_FACT'
user NDGV value(19) = -1.0
user NDGV name(20)  = 'PP_HYD_FACT'
user NDGV value(20) = -4.0
user NDGV name(21)  = 'PP_HG_FACT'
user NDGV value(21) = -2.0
user NDGV name(22)  = 'PP_HC_FACT'
user NDGV value(22) = -1.0
user NDGV name(23)  = 'PP_POLY_FACT'
user NDGV value(23) =  -1.0
user NDGV name(24)  = 'PP_COKE_FACT'
user NDGV value(24) =  -1.0
user NDGV name(25)  = 'ACT_DIST_INTERCEPT'
user NDGV value(25) =  1.0
user NDGV name(26)  = 'ACT_DIST_COEFF'
user NDGV value(26) =  0.0
user NDGV name(27)  = 'ACT_DIST_EXPONENT'
user NDGV value(27) =  1.0
user NDGV name(28)  = 'CokC6Mult'
user NDGV value(28) =  1.0
user NDGV name(29)  = 'CokC7Mult'
user NDGV value(29) =  1.0
user NDGV name(30)  = 'CokC8Mult'
user NDGV value(30) =  1.0
user NDGV name(31)  = 'CokC9Mult'
user NDGV value(31) =  1.0
user NDGV name(32)  = 'CokC10Mult'
user NDGV value(32) =  1.0
user NDGV name(33)  = 'CokC11Mult'
user NDGV value(33) =  1.0
user NDGV name(34)  = 'CokC12Mult'
user NDGV value(34) =  1.0
user NDGV name(35)  = 'CokC13Mult'
user NDGV value(35) =  1.0
user NDGV name(36)  = 'CokC14Mult'
user NDGV value(36) =  1.0
user NDGV name(37)  = 'CokBaseH2HC'
user NDGV value(37) =  1.0
user NDGV name(38)  = 'CokPresCorr'
user NDGV value(38) =  1.0
user NDGV name(39)  = 'CokH2HCCorr'
user NDGV value(39) =  1.0
user NDGV name(40)  = 'Coke_P_REF'
user NDGV value(40) =  9.809300000000e+004


! Define Reaction Mechanism
Reaction Mechanism = start

! Reaction Type: Isomerization
! Reaction 1:
  MBP6ISOM: SBP6 <=> MBP6    :USER1

! Reaction 2:
  SBP6ISOM: NP6 <=> SBP6     :USER1


! Reaction 3:
  MBP7ISOM: SBP7 <=> MBP7    :USER1

! Reaction 4:
  SBP7ISOM: NP7 <=> SBP7     :USER1

! Reaction 5:
  MBP8ISOM: SBP8 <=> MBP8    :USER1

! Reaction 6:
  SBP8ISOM: NP8 <=> SBP8     :USER1

! Reaction 7:
  IP9ISOM: NP9 <=> IP9       :USER1

! Reaction 8:
  IP10ISOM: NP10 <=> IP10    :USER1

! Reaction 9:
  IP11ISOM: NP11 <=> IP11    :USER1

! Reaction Type: Ring Closure / Opening
! Reaction 10:
  NP5RINGC: P5  <=> 5N5 + H2      :USER2

! Reaction 11:
  NP6RINGC: NP6 <=> 5N6 + H2      :USER2

! Reaction 12:
! NP62RINGC:  NP6 <=> 6N6  + H2   :USER2
  NP62RINGC:  6N6  + H2  => NP6   :USER2

! Reaction 13:
  SBP7RINGC: SBP7 <=> 5N7 + H2    :USER2

! Reaction 14:
  NP71RINGC: NP7 <=> 5N7 + H2     :USER2

! Reaction 15:
  NP72RINGC: NP7 <=> 6N7 + H2     :USER2

! Reaction 16:
  MBP8RINGC: MBP8 <=> 5N8 + H2    :USER2

! Reaction 17:
  SBP81RINGC: SBP8 <=> 5N8 + H2   :USER2

! Reaction 18:
  SBP82RINGC: SBP8 <=> 6N8 + H2   :USER2

! Reaction 19:
  NP81RINGC: NP8 <=> 5N8 + H2     :USER2

! Reaction 20:
  NP82RINGC: NP8 <=> 6N8 + H2     :USER2

! Reaction 21:
  IP91RINGC: IP9 <=> 5N9 + H2     :USER2

! Reaction 22:
  IP92RINGC: IP9 <=> 6N9 + H2     :USER2

! Reaction 23:
  NP91RINGC: NP9 <=> 5N9 + H2     :USER2

! Reaction 24:
  NP92RINGC: NP9 <=> 6N9 + H2     :USER2

! Reaction 25:
  IP101RINGC: IP10 <=> 5N10 + H2     :USER2

! Reaction 26:
  IP102RINGC: IP10 <=> 6N10 + H2     :USER2

! Reaction 27:
  NP101RINGC: NP10 <=> 5N10 + H2     :USER2

! Reaction 28:
  NP102RINGC: NP10 <=> 6N10 + H2     :USER2

! Reaction 29:
  IP111RINGC: IP11 <=> 5N11 + H2     :USER2

! Reaction 30:
  IP112RINGC: IP11 <=> 6N11 + H2     :USER2

! Reaction 31:
  NP111RINGC: NP11 <=> 5N11 + H2     :USER2

! Reaction 32:
  NP112RINGC: NP11 <=> 6N11 + H2     :USER2

! Reaction 33:
  P12RINGC:   P12  <=> N12  + H2     :USER2

! Reaction 34:
  P13RINGC:   P13  <=> N13  + H2     :USER2

! Reaction 35:
  P14RINGC:   P14  <=> N14  + H2     :USER2

! Reaction Type: Ring Expansion
! Reaction 36:
  N6RINGEx: 5N6 <=> 6N6              :USER3

! Reaction 37:
  N7RINGEx: 5N7 <=> 6N7              :USER3

! Reaction 38:
  N8RINGEx: 5N8 <=> 6N8              :USER3

! Reaction 39:
  N9RINGEx: 5N9 <=> 6N9              :USER3

! Reaction 40:
  N10RINGEx: 5N10 <=> 6N10           :USER3

! Reaction 41:
  N11RINGEx: 5N11 <=> 6N11           :USER3

! Reaction Type: Dehydrogenation/hydrogenation
! Reaction 42:
  6NDehydrog: 6N6 <=> A6 + 3*H2         :USER4

! Reaction 43:
  7NDehydrog: 6N7 <=> A7 + 3*H2         :USER4

! Reaction 44:
  8NDehydrog: 6N8 <=> A8 + 3*H2         :USER4

! Reaction 45:
  9NDehydrog: 6N9 <=> A9 + 3*H2         :USER4

! Reaction 46:
  10NDehydrog: 6N10 <=> A10 + 3*H2      :USER4

! Reaction 47:
  11NDehydrog: 6N11 <=> A11 + 3*H2      :USER4

! Reaction 48:
  12NDehydrog:  N12 <=> A12 + 3*H2      :USER4

! Reaction 49:
  13NDehydrog:  N13 <=> A13 + 3*H2      :USER4

! Reaction 50:
  14NDehydrog:  N14 <=> A14 + 3*H2      :USER4

! Reaction Type: Hydrogenolysis (Hydgenol) or Hydrogenolysis/Hydrodealkylation (Hydrogde)
! Reaction 51:
  MBP6Hydgenol: MBP6 + H2 => ( P5  +  P1 ) ,  ( P4  +  P2 ) ,
                             ( P3  +  P3 )    :USER5   :EXTGRP

! Reaction 52:
  SBP6Hydgenol: SBP6 + H2 => ( P5  +  P1 ) ,  ( P4  +  P2 ) ,
                             ( P3  +  P3 )    :USER5   :EXTGRP

! Reaction 53:
  NP6Hydgenol:  NP6  + H2 => ( P5  +  P1 ) ,  ( P4  +  P2 ) ,
                             ( P3  +  P3 )    :USER5   :EXTGRP

! Reaction 54:
  5N6Hydgenol:  5N6  + H2 =>   5N5 +  P1      :USER5

! Reaction 55:
  MBP7Hydgenol: MBP7 + H2 => ( SBP6 + P1 ) , ( P5   + P2 ) ,
                             ( P4   + P3 )    :USER5  :EXTGRP

! Reaction 56:
  SBP7Hydgenol: SBP7 + H2 => ( NP6 + P1  ) , ( P5   + P2 ) ,
                             ( P4   + P3 )    :USER5  :EXTGRP

! Reaction 57:
  NP7Hydgenol:  NP7 + H2  => ( NP6 + P1  ) , ( P5   + P2 ) ,
                             ( P4   + P3 )    :USER5  :EXTGRP

! Reaction 58:
  5N7Hydrogde: 5N7 + H2 => ( 5N6 + P1  )   , ( 5N5  + P2 ) :USER5  :EXTGRP


! Reaction 59:
  6N7Hydrogde: 6N7 + H2 =>   6N6 + P1         :USER5


! Reaction 60:
  MBP8Hydgenol: MBP8 + H2 => ( SBP7 + P1 ) , ( SBP6 + P2 ) ,
                             ( P5   + P3 ) , ( P4   + P4 ) :USER5  :EXTGRP



! Reaction 61:
  SBP8Hydgenol: SBP8 + H2 => ( NP7  + P1 ) , ( NP6  + P2 ) ,
                             ( P5   + P3 ) , ( P4   + P4 ) :USER5  :EXTGRP


! Reaction 62:
  NP8Hydgenol: NP8   + H2 => ( NP7  + P1 ) , ( NP6  + P2 ) ,
                             ( P5   + P3 ) , ( P4   + P4 ) :USER5  :EXTGRP

! Reaction 63:
  5N8Hydrogde: 5N8 + H2 => ( 5N7  + P1 ) , ( 5N6  + P2 ) ,
                           ( 5N5  + P3 ) :USER5  :EXTGRP


! Reaction 64:
  6N8Hydrogde: 6N8 + H2 => ( 6N7  + P1 ) , ( 6N6  + P2 ) :USER5  :EXTGRP

! Reaction 65:
  IP9Hydgenol: IP9 + H2 => ( SBP8 + P1 ) , ( SBP7 + P2 ) ,
                           ( SBP6 + P3 ) , ( P5   + P4 ) :USER5  :EXTGRP

! Reaction 66:
  NP9Hydgenol: NP9 + H2 => ( NP8  + P1 ) , ( NP7  + P2 ) ,
                           ( NP6  + P3 ) , ( P5   + P4 ) :USER5  :EXTGRP

! Reaction 67:
  5N9Hydrogde: 5N9 + H2 => ( 5N8  + P1 ) , ( 5N7  + P2 ) ,
                           ( 5N6  + P3 ) , ( 5N5  + P4)  :USER5  :EXTGRP

! Reaction 68:
  6N9Hydrogde: 6N9 + H2 => ( 6N8  + P1 ) , ( 6N7  +  P2 ) ,
                           ( 6N6  + P3 )   :USER5  :EXTGRP

! Reaction 69:
  IP10Hydgenol: IP10 + H2 => ( IP9  + P1 ) , ( SBP8 + P2 ) ,
                             ( SBP7 + P3 ) , ( SBP6 + P4 ) ,
                             ( P5   + P5 ) :USER5  :EXTGRP

! Reaction 70:
  NP10Hydgenol: NP10 + H2 => ( NP9  + P1 ) , ( NP8  + P2 ) ,
                             ( NP7  + P3 ) , ( NP6  + P4 ) ,
                             ( P5   + P5 ) :USER5  :EXTGRP


! Reaction 71:
  5N10Hydrogde: 5N10 + H2 => ( 5N9  + P1 ) ,  ( 5N8  + P2 ) ,
                             ( 5N7  + P3 ) ,  ( 5N6  + P4 ) ,
                             ( 5N5  + P5 ) :USER5  :EXTGRP

! Reaction 72:
  6N10Hydrogde: 6N10 + H2 => ( 6N9  + P1 ) , ( 6N8  + P2 ) ,
                             ( 6N7  + P3 ) , ( 6N6  + P4 ) :USER5  :EXTGRP

! Reaction 73:
  IP11Hydgenol: IP11 + H2  =>  ( IP10 + P1 ) , ( IP9  + P2 ) ,
                               ( SBP8 + P3 ) , ( SBP7 + P4 ) ,
                               ( SBP6 + P5 )               :USER5  :EXTGRP

! Reaction 74:
  NP11Hydgenol: NP11 + H2  =>  ( NP10 + P1 ) , ( NP9  + P2 ) ,
                               ( NP8  + P3 ) , ( NP7  + P4 ) ,
                               ( NP6  + P5 )               :USER5  :EXTGRP

! Reaction 75:
  5N11Hydrogde: 5N11 + H2 => ( 5N10 +  P1 ) , ( 5N9 + P2 ) ,
                             ( 5N8  +  P3 ) , ( 5N7 + P4 ) ,
                             ( 5N6  +  P5 ) , ( 5N5 + SBP6 ) :USER5  :EXTGRP


! Reaction 76:
  6N11Hydrogde: 6N11 + H2 => ( 6N10 +  P1 ) , ( 6N9 + P2 ) ,
                             ( 6N8  +  P3 ) , ( 6N7 + P4 ) ,
                             ( 6N6  +  P5 )                  :USER5  :EXTGRP


! Reaction Type: Hydrocracking (Hydroc)

! Reaction 77:
P5Hydroc:     P5   + H2  =>  ( P4 + P1 ) , ( P3 + P2 ) :USER6  :EXTGRP

! Reaction 78:
MBP6Hydroc:   MBP6 + H2  =>  ( P5 + P1 ) , ( P4 + P2 ) ,
                             ( P3 + P3 )                :USER6  :EXTGRP
! Reaction 79:
SBP6Hydroc:   SBP6 + H2  =>  ( P5 + P1 ) , ( P4 + P2 ) ,
                             ( P3 + P3 )               :USER6  :EXTGRP


! Reaction 80:
NP6Hydroc:    NP6  + H2  =>  ( P5 + P1 ) , ( P4 + P2 ) ,
                             ( P3 + P3 )                :USER6  :EXTGRP

! Reaction 81:
MBP7Hydroc:   MBP7 + H2  =>  ( SBP6 + P1 ) , ( P5 + P2 ) ,
                             ( P4   + P3 )              :USER6  :EXTGRP

! Reaction 82:
SBP7Hydroc:   SBP7 + H2  =>  ( NP6  + P1 ) , ( P5 + P2 ) ,
                             ( P4   + P3 )              :USER6  :EXTGRP

! Reaction 83:
NP7Hydroc:    NP7  + H2  =>  ( NP6  + P1 ) , ( P5 + P2 ) ,
                             ( P4   + P3 )              :USER6  :EXTGRP

! Reaction 84:
MBP8Hydroc:   MBP8 + H2  =>  ( SBP7 + P1 ) , ( SBP6 +  P2 ) ,
                             ( P5   + P3 ) , ( P4   +  P4 ) :USER6  :EXTGRP

! Reaction 85:
SBP8Hydroc:   SBP8 + H2  =>  ( NP7  + P1 ) , ( NP6  +  P2 ) ,
                             ( P5   + P3 ) , ( P4   +  P4 ) :USER6  :EXTGRP

! Reaction 86:
NP8Hydroc:    NP8  + H2  =>  ( NP7  + P1 ) , ( NP6  +  P2 ) ,
                             ( P5   + P3 ) , ( P4   +  P4 ) :USER6  :EXTGRP

! Reaction 87:
IP9Hydroc:    IP9  + H2  =>  ( SBP8 + P1 ) , ( SBP7 +  P2 ) ,
                             ( SBP6 + P3 ) , ( P5   +  P4 ) :USER6  :EXTGRP

! Reaction 88:
NP9Hydroc:    NP9  + H2  =>  ( NP8  + P1 ) , ( NP7  +  P2 ) ,
                             ( NP6  + P3 ) , ( P5   +  P4 ) :USER6  :EXTGRP

! Reaction 89:
IP10Hydroc:   IP10 + H2  =>  ( IP9  + P1 ) , ( SBP8 + P2 ) ,
                             ( SBP7 + P3 ) , ( SBP6 + P4 ) ,
                             ( P5   + P5 )                  :USER6  :EXTGRP

! Reaction 90:
NP10Hydroc:   NP10 + H2  =>  ( NP9  + P1 ) , ( NP8  + P2 ) ,
                             ( NP7  + P3 ) , ( NP6  + P4 ) ,
                             ( P5   + P5 )                  :USER6  :EXTGRP

! Reaction 91:
IP11Hydroc:   IP11 + H2  =>  ( IP10 + P1 ) , ( IP9  + P2 ) ,
                             ( SBP8 + P3 ) , ( SBP7 + P4 ) ,
                             ( SBP6 + P5 )                  :USER6  :EXTGRP

! Reaction 92:
NP11Hydroc:   NP11 + H2  =>  ( NP10 + P1 ) , ( NP9  + P2 ) ,
                             ( NP8  + P3 ) , ( NP7  + P4 ) ,
                             ( NP6  + P5 )                  :USER6  :EXTGRP

! Reaction 93:
P12Hydroc:    P12  + H2  =>  ( IP11 + P1 ) , ( IP10 + P2 ) ,
                             ( IP9  + P3 ) , ( SBP8 + P4 ) ,
                             ( SBP7 + P5 ) , ( SBP6 + SBP6) :USER6  :EXTGRP
! Reaction 94:
P13Hydroc:    P13  + H2  =>  ( P12  + P1 ) , ( IP11 + P2 ) ,
                             ( IP10 + P3 ) , ( IP9  + P4 ) ,
                             ( SBP8 + P5 ) , ( SBP7 + SBP6) :USER6  :EXTGRP

! Reaction 95:
P14Hydroc:    P14  + H2  =>  ( P13  + P1 ) , ( P12  + P2 ) ,
                             ( IP11 + P3 ) , ( IP10 + P4 ) ,
                             ( IP9  + P5 ) , ( SBP8 + SBP6),
                             ( SBP7 + SBP7) :USER6  :EXTGRP

! Reaction Type: Hydrodealkylation
! Reaction 96:
A7Hydrocde:  A7  + H2 =>  A6+P1                           :USER6

! Reaction 97:
A8Hydrocde:  A8  + H2 => ( A7  + P1 ) ,  ( A6  + P2 )     :USER6  :EXTGRP
! Reaction 98:
A9Hydrocde:  A9  + H2 => ( A8  + P1 ) ,  ( A7  + P2 ) ,
                         ( A6  + P3 )                     :USER6  :EXTGRP

! Reaction 99:
A10Hydrocde: A10 + H2 => ( A9  + P1 ) ,  ( A8  + P2 ) ,
                         ( A7  + P3 ) ,  ( A6  + P4 )     :USER6  :EXTGRP

! Reaction 100:
A11Hydrocde: A11 + H2 => ( A10 + P1 ) ,  ( A9  + P2 ) ,
                         ( A8  + P3 ) ,  ( A7  + P4 ) ,
                         ( A6  + P5 )                     :USER6  :EXTGRP

! Reaction 101:
A12Hydrocde: A12 + H2 => ( A11 + P1 ) ,  ( A10 + P2 ) ,
                         ( A9  + P3 ) ,  ( A8  + P4 ) ,
                         ( A7  + P5 ) ,  ( A6  + SBP6 )   :USER6  :EXTGRP

! Reaction 102:
A13Hydrocde: A13 + H2 => ( A12 + P1 ) ,  ( A11 + P2 ) ,
                         ( A10 + P3 ) ,  ( A9  + P4 ) ,
                         ( A8  + P5 ) ,  ( A7  + SBP6),
                         ( A6  + SBP7)                    :USER6  :EXTGRP

! Reaction 103:
A14Hydrocde: A14 + H2 => ( A13 + P1 ) ,  ( A12 + P2 ) ,
                         ( A11 + P3 ) ,  ( A10 + P4 ) ,
                         ( A9  + P5 ) ,  ( A8  + SBP6),
                         ( A7  + SBP7),  ( A6  + SBP8)    :USER6  :EXTGRP

! Reaction Type: Polymerization (Poly)
! Reaction 104:
A71Poly: A7 + P3 => A10 + H2         :USER7

! Reaction 105:
A72Poly: A7 + P4 => A11 + H2         :USER7

! Reaction 106:
A73Poly: A7 + P5 => A12 + H2         :USER7

! Reaction 107:
A81Poly: A8 + P2 => A10 + H2         :USER7

! Reaction 108:
A82Poly: A8 + P3 => A11 + H2         :USER7

! Reaction 109:
A83Poly: A8 + P4 => A12 + H2         :USER7

! Reaction Type: Coke Make(Coke)
! Reaction 110:
PTOCoke:   MBP6,  SBP6,  NP6   , MBP7,  SBP7 ,  NP7  ,
           MBP8,  SBP8,  NP8   , IP9 ,  NP9  ,
           IP10,  NP10, IP11,  NP11 ,  P12 , P13 ,
           P14  =>COKE,H2  :EXT1 :USER8

! Reaction 111:
NTOCoke:  5N6, 5N7, 5N8, 5N9, 5N10, 5N11, N12, N13,
          N14 =>COKE,H2  :EXT1 :USER9

! Reaction 112:
ATOCoke:  A6, A7, A8, A9, A10, A11, A12, A13,
          A14       =>COKE,H2  :EXT1 :USER10

Reaction Mechanism = end

!  Activity class definition
!  Catact :    Overall Catalyst Activity factor
!  Acid:       Acid activity factor
!  Metal:      Metal Activity factor
!  Isomer:     Isomerization activity factor
!  Ringcl:     Ring closure/cyclization factor
!  Ringexp:    Ring expansion factor
!  Dehydgen:   Dehydrogenation activity factor
!  Hydgenol:   Hydrogenolysis activity factor
!  Hydcrac:    Hydrocracking activity factor
!  Hydgenolde: Hydrogenolysis/Hydrodealkylation activity factor
!  Hydcracde:  Hydrocracking/Hydrodealkaylation activity factor
!  CokGenRxAct:Overall Coke Make Activity factor Per Reactor
!  CokPrecFact:Feed Coking Potential - Activity factor Per Reactor
!  GenCokeAct: Coke Make Activity factor Per Reactor
!  CokRxBias:
!  CokParaF:   Paraffin to Coke Activity factor
!  CokNapaF:   Napthene to Coke Activity factor
!  CokAroaF:   Aromatic to Coke Activity factor
!  Poly:       Polymerization Activity factor

Activity Class Name = Catact, Acid, Metal, SBPIsom, MBPIsom, IPIsom
Activity Class Name = Ringcl, Ringexp, Dehydgen, Hydgenol, Hydcrac
Activity Class Name = Hydgenolde, Hydcracde
Activity Class Name = Poly
Activity Class Name = CokGenRxAct, CokPrecFact, GenCokeAct,CokRxMult
Activity Class Name = CokParAF, CokNapAF,CokAroAF

Activity Class Method (Catact, acid, metal)         = scalar  ! scalar, Quadratic, exponential
Activity Class Method (SBPIsom, MBPIsom, IPIsom, Ringcl, Ringexp)     = scalar  ! scalar, Quadratic, exponential
Activity Class Method (Dehydgen, Hydgenol, Hydcrac) = scalar  ! scalar, Quadratic, exponential
Activity Class Method (Hydgenolde, Hydcracde)       = scalar  ! scalar, Quadratic, exponential
Activity Class Method (Poly)       = scalar  ! scalar, Quadratic, exponential
Activity Class Method (CokGenRxAct, CokPrecFact, GenCokeAct) = scalar  ! scalar, Quadratic, exponential
Activity Class Method (CokParAF, CokNapAF,CokAroAF)       = scalar  ! scalar, Quadratic, exponential

!Activity(*ISOM)     = Catact, acid, Isomer
Activity(SBP*ISOM)  = Catact, acid, SBPIsom
Activity(MBP*ISOM)  = Catact, acid, MBPIsom
Activity(IP*ISOM)   = Catact, acid, IPIsom

!Activity(*RINGC)    = Catact, acid, metal, Ringcl
Activity(*RINGC)    = Catact, Ringcl

!Activity(*RINGEx)   = Catact, acid, metal, Ringexp
Activity(*RINGEx)   = Catact, Ringexp

Activity(*Dehydrog) = Catact, metal, Dehydgen

Activity(*Hydgenol) = Catact, metal, Hydgenol

Activity(*Hydroc)   = Catact, acid, Hydcrac

Activity(*Hydrocde) = Catact, acid, Hydcracde

Activity(*Hydrogde) = Catact, metal, Hydgenolde

Activity(*Poly) = Catact, acid, Poly

Activity(PTOCoke) = CokGenRxAct,CokPrecFact,GenCokeAct,CokRxMult,CokParAF

Activity(NTOCoke) = CokGenRxAct,CokPrecFact,GenCokeAct,CokRxMult,CokNapAF

Activity(ATOCoke) = CokGenRxAct,CokPrecFact,GenCokeAct,CokRxMult,CokAroAF

!   Index    Log(A)         (E/R) R=8.31431J/mol/k in units 1000 K
!K = A + B/T + C/T^2 + D/T^3


Kinetic Parameter Data = start
!Frequency Factors and Activation Energies
     1     1.7987977D+01    2.0129000D+01
     2     2.0590667D+01    2.0129000D+01
     3     1.8518605D+01    2.0129000D+01
     4     2.1246074D+01    2.0129000D+01
     5     1.8729914D+01    2.0129000D+01
     6     2.1900000D+01    2.0129000D+01
     7     2.2541854D+01    2.0129000D+01
     8     2.3123775D+01    2.0129000D+01
     9     2.3756298D+01    2.0129000D+01
    10     2.0574271D+01    2.2645000D+01
    11     1.9657981D+01    2.2645000D+01
    12     1.9657981D+01    2.2645000D+01
    13     2.1133887D+01    2.2645000D+01
    14     2.2183709D+01    2.2645000D+01
    15     2.0979736D+01    2.2645000D+01
    16     2.1713706D+01    2.2645000D+01
    17     2.3100000D+01    2.2645000D+01
    18     2.1896027D+01    2.2645000D+01
    19     2.3100000D+01    2.2645000D+01
    20     2.2743325D+01    2.2645000D+01
    21     2.1976070D+01    2.2645000D+01
    22     2.1976070D+01    2.2645000D+01
    23     2.3362364D+01    2.2645000D+01
    24     2.3005689D+01    2.2645000D+01
    25     2.2244334D+01    2.2645000D+01
    26     2.2244334D+01    2.2645000D+01
    27     2.3630628D+01    2.2645000D+01
    28     2.3273953D+01    2.2645000D+01
    29     2.2743325D+01    2.2645000D+01
    30     2.2743325D+01    2.2645000D+01
    31     2.4129619D+01    2.2645000D+01
    32     2.3772944D+01    2.2645000D+01
    33     2.4435001D+01    2.2645000D+01
    34     2.4767707D+01    2.2645000D+01
    35     2.5045910D+01    2.2645000D+01
    36     2.0843325D+01    2.0129000D+01
    37     2.0976856D+01    2.0129000D+01
    38     2.1200000D+01    2.0129000D+01
    39     2.1339762D+01    2.0129000D+01
    40     2.1500105D+01    2.0129000D+01
    41     2.1670004D+01    2.0129000D+01
    42     1.8685202D+01    1.9000000D+01
    43     1.9483709D+01    1.9000000D+01
    44     2.0400000D+01    1.9000000D+01
    45     2.0736472D+01    1.9000000D+01
    46     2.1188457D+01    1.9000000D+01
    47     2.1531402D+01    1.9000000D+01
    48     2.1786294D+01    1.9000000D+01
    49     2.2191759D+01    1.9000000D+01
    50     2.2702585D+01    1.9000000D+01
    51     2.0139838D+01    3.1444000D+01
    52     2.9350178D+01    3.1444000D+01
    53     1.0929497D+01    3.1444000D+01
    54     1.0117415D+01    3.1444000D+01
    55     2.0591823D+01    3.1444000D+01
    56     2.9802163D+01    3.1444000D+01
    57     1.1381482D+01    3.1444000D+01
    58     2.8643325D+01    3.1444000D+01
    59     2.7690667D+01    3.1444000D+01
    60     2.1189660D+01    3.1444000D+01
    61     3.0400000D+01    3.1444000D+01
    62     1.1979319D+01    3.1444000D+01
    63     2.9470004D+01    3.1444000D+01
    64     2.8489174D+01    3.1444000D+01
    65     3.0805465D+01    3.1444000D+01
    66     1.2384784D+01    3.1444000D+01
    67     3.0252763D+01    3.1444000D+01
    68     2.9262364D+01    3.1444000D+01
    69     3.1093147D+01    3.1444000D+01
    70     1.2672466D+01    3.1444000D+01
    71     3.0945910D+01    3.1444000D+01
    72     3.0029619D+01    3.1444000D+01
    73     3.1904077D+01    3.1444000D+01
    74     1.3483397D+01    3.1444000D+01
    75     3.1772589D+01    3.1444000D+01
    76     3.0704748D+01    3.1444000D+01
    77     2.8939352D+01    2.7677000D+01
    78     2.9152926D+01    2.7677000D+01
    79     2.8667419D+01    2.7677000D+01
    80     2.9450178D+01    2.7677000D+01
    81     2.9608402D+01    2.7677000D+01
    82     2.9113706D+01    2.7677000D+01
    83     2.9902163D+01    2.7677000D+01
    84     3.0212318D+01    2.7677000D+01
    85     2.9701492D+01    2.7677000D+01
    86     3.0500000D+01    2.7677000D+01
    87     3.0394639D+01    2.7677000D+01
    88     3.0905465D+01    2.7677000D+01
    89     3.0682322D+01    2.7677000D+01
    90     3.1193147D+01    2.7677000D+01
    91     3.1493252D+01    2.7677000D+01
    92     3.2004077D+01    2.7677000D+01
    93     3.2514903D+01    2.7677000D+01
    94     3.3064949D+01    2.7677000D+01
    95     3.3495732D+01    2.7677000D+01
    96     2.7269217D+01    2.9300000D+01
    97     2.7700000D+01    2.9300000D+01
    98     2.8230628D+01    2.9300000D+01
    99     2.8693252D+01    2.9300000D+01
   100     2.9135085D+01    2.9300000D+01
   101     2.9491759D+01    2.9300000D+01
   102     3.0007573D+01    2.9300000D+01
   103     3.0644439D+01    2.9300000D+01
   104     1.9700000D+01    2.0129000D+01
   105     1.9700000D+01    2.0129000D+01
   106     1.9700000D+01    2.0129000D+01
   107     1.9700000D+01    2.0129000D+01
   108     1.9700000D+01    2.0129000D+01
   109     1.9700000D+01    2.0129000D+01
   110     6.1398000D+01    4.5362754D+04
   111     3.7205000D+01    2.4740478D+04
   112     3.1352000D+01    2.3708762D+04
!
! Reversible Reaction Equilibrium K Coefficients
       1   1  -1.7326500D+00         8.1943400D+02    0.D0     0.D0
       2   2   8.0499000D-01         4.1020200D+02    0.D0     0.D0
       3   3  -1.7326500D+00         8.1943400D+02    0.D0     0.D0
       4   4   8.0499000D-01         4.1020200D+02    0.D0     0.D0
       5   5  -1.7326500D+00         8.1943400D+02    0.D0     0.D0
       6   6   8.0499000D-01         4.1020200D+02    0.D0     0.D0
       7   7   8.0499000D-01         4.1020200D+02    0.D0     0.D0
       8   8   8.0499000D-01         4.1020200D+02    0.D0     0.D0
       9   9   8.0499000D-01         4.1020200D+02    0.D0     0.D0
      10  10   9.7599000D+00        -7.2521000D+03    0.D0     0.D0
      11  11   9.7599000D+00        -7.2521000D+03    0.D0     0.D0
      13  12   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      14  13   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      15  14   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      16  15   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      17  16   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      18  17   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      19  18   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      20  19   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      21  20   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      22  21   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      23  22   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      24  23   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      25  24   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      26  25   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      27  26   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      28  27   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      29  28   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      30  29   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      31  30   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      32  31   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      33  32   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      34  33   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      35  34   7.1200000D+00        -4.4440000D+03    0.D0     0.D0
      36  35   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
      37  36   4.1365379D+00         2.1809000D+03    0.D0     0.D0
      38  37  -3.2388000D+00         2.2529000D+03    0.D0     0.D0
      39  38  -4.2021000D+00         3.2949000D+03    0.D0     0.D0
      40  39  -4.1885000D+00         4.4057000D+03    0.D0     0.D0
      41  40  -4.4721000D+00         5.7055000D+03    0.D0     0.D0
      42  41   5.5000000D+01        -2.5251000D+04    0.D0     0.D0
      43  42   5.5000000D+01        -2.5251000D+04    0.D0     0.D0
      44  43   5.5000000D+01        -2.5251000D+04    0.D0     0.D0
      45  44   5.5000000D+01        -2.5251000D+04    0.D0     0.D0
      46  45   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
      47  46   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
      48  47   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
      49  48   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
      50  49   4.6150000D+01        -2.5251000D+04    0.D0     0.D0
! Reversible reaction equilibrium K factors
        1    1.0D2
        2    1.0D2
        3    1.0D2
        4    1.0D2
        5    1.0D2
        6    1.0D2
        7    1.0D2
        8    1.0D2
        9    1.0D2
       10    1.0D2
       11    1.0D2
       12    1.0D2
       13    1.0D2
       14    1.0D2
       15    1.0D2
       16    1.0D2
       17    1.0D2
       18    1.0D2
       19    1.0D2
       20    1.0D2
       21    1.0D2
       22    1.0D2
       23    1.0D2
       24    1.0D2
       25    1.0D2
       26    1.0D2
       27    1.0D2
       28    1.0D2
       29    1.0D2
       30    1.0D2
       31    1.0D2
       32    1.0D2
       33    1.0D2
       34    1.0D2
       35    1.0D2
       36    1.0D2
       37    1.0D2
       38    1.0D2
       39    1.0D2
       40    1.0D2
       41    1.0D2
       42    1.0D2
       43    1.0D2
       44    1.0D2
       45    1.0D2
       46    1.0D2
       47    1.0D2
       48    1.0D2
       49    1.0D2
Kinetic Parameter Data = end

