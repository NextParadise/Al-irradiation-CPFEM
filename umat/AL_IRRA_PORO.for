C-------------------------------------jiaqingshi@sjtu.edu.cn----------------------------------------
C---STATEMENT: NEITHER THE AUTHORS NOR SJTU GUARANTEES THE TECHNICAL CORRECTNESS OF THIS SUBROUTINE.
C   RERFERENCES:                                                                 *******************
C     H. Lim et al. / J. Mech. Phys. Solids 74 (2015) 80¨C96                      *******************
C     L.M. Garrison et al. / Journal of Nuclear Materials 518 (2019) 208-225     *******************
C     S. Krishna et al. / Philosophical Magazine Vol. 90, No. 30, 2010, 4013¨C4025*******************
C***************************************************************************************************
C*****IMPORTANT NOTICES*****************************************************************************
C***  1. USE 'MMPa==N/um^2' 's' 'K' UNLESS OTHERWISE SPECIFIED.                                  ***
C***  2. RD direction is properties 57 - 59, TD direction is properties 60 - 61                  ***
C***  3. For example, 1. 0. 0. 0. 1. 0. is set X axis as RD, Y axis as TD.                       ***
C***     Recommend using Z(ND) as loading axis.                                                  ***
C***  4. Euler angles are used to rotate RD TD ND to local crystal orientation.                  ***
C***  5. DEPVAR(NSTATV) >= 27*NSLPTL+60, 24 slip systems should be 708.                          ***
C***  6. Use C3D8R elements with enhanced hour-glass control.                                    ***
C***  7. Select nlgeom=YES to avoid singularity.                                                 ***
C***  8. Search 'modify' to quickly locate places where you need to modify mannully.             ***
C***  9. No immobile dislocations, can be mannully changed.                                      ***
C***  10.Name rules: DDMODGOD, the 1st D = partial or increament, the 2nd D is dislocation,MO=   ***
C***     mobile dislocaitons, IM = immobile, DF= irradation defect, 111=111 DL, 100 =voids or 100***
C***     DL, PRE=precipitations, TOT=total, NS=non schmid effect, G=gamma, S=diameter, R=radius, ***
C***     RHO=density, CAP=capture, EXP=exponential, P=parameter, MUL=multiply, DYN=dynamic,LEN=  ***
C***     length, 0=original, OD=old, SLP=slip, 1=current, N=number, IS=boolean                   ***
C***************************************************************************************************
C***************************************************************************************************
C---------------------------------------------------------------------------------------------------
C***************************************************************************************************
C--------------CONTENTS OF VARIBLES-----------------------------------------------------------------
C     TCRIT=critical temperature where the thermal part of the lattice friction is negligible
C     GRAPP=applied gamma (strain) rate 
C     TKELV=deformation temperature, in Kelvin
C     RMIM= rate of mobile dislocations turning into imobile dislocations
C
C     ANS1=constant in T/AT term of non-Schmid effect tensor
C     ANS2=constant in the first non-glide term of non-Schmid effect tensor
C     ANS3=constant in the second non-glide term of non-Schmid effect tensor
C
C     dHkp=pre-expo coefficient in the Kocks kink-pair screw dislocation mobility model, in J
C     Boltz=boltzmann coefficent, in J/K
C     pEXP=expo p in Kocks model
C     qEXP=expo q in Kocks model
C     Voh=V0*h, V0 is an attempt frequency, and h is the height of the kink-pair
C
C     SIGMA0=intrinsic frictional resistance, Hall-Petch relation, UNIT MPa.
C     HPCOEF=Hall-Petch coefficient, UNIT MPa*sqrt(um), USELESS IN CURRENT VERSION
C     GSIZE=average grain size, UNIT um, USELESS IN CURRENT VERSION
C     BURGER=Burgers vector magnitude um.
C     HRHO=hardening coefficient related to line dislocation density.
C     H111=hardening coefficient related to 111 dislocation loop density.
C
C*****IN THE CURRENT VERSION, WE TREAT ALL LOOPS AS 111 LOOPS, AND VOIDS ARE TREATED AS 100.*******
C
C     H100=hardening coefficient related to 111 dislocation loop density.
C     HPRE=hardening coefficient related to precipitation density.
C     PMUL=parameter for dislocation multiplication constant.
C     RCAP=capture radius for mutual annihilation of dislocation dipoles, USELESS IN CURRENT VERSION
C     PDYN=parameter for dislocation recovery constant
C     R111(12)=capture radius for annihilation of 111 dis-loops (each slip system may be different).
C     R100(12)=capture radius for annihilation of 100 dis-loops (each slip system may be different).
C     RPRE(12)=capture radius for annihilation of precipitation (each slip system may be different).
C     S111(12)=diameter of 111 dis-loops (slip system may be different from each other).
C     S100(12)=diameter of 100 dis-loops (slip system may be different from each other).
C     SPRE(12)=diameter of 100 dis-loops (slip system may be different from each other).
C     PC=parameter c used in dis-loop evolution equation, USELESS IN CURRENT VERSION
C     BRHO=trapping coefficients associated with line dislocations
C     B111=trapping coefficients associated with <111> dislocation loops
C     B100=trapping coefficients associated with <111> dislocation loops
C   BPRE=trapping coefficients associated with precipitation
C
C     DISD=dislocation density of each slip system (mobile+immobile).
C     DMD=mobile dislocation density of each slip system.
C     DIMD=immobile dislocation density of each slip system, USELESS IN CURRENT VERSION
C     DEFD=defect density of each slip system (111+100+pre). 
C     DF111=111 dislocation loop density of each slip system.
C     DF100=100 dislocation loop density of each slip system.
C     DFPRE=precipitation density of each slip system.
C     EFFPAT=the effective mean free path of each slip system, USELESS IN CURRENT VERSION     
C
C     TOTDIS=total dislocation density (sum on slip systems and mobile+immobile). 
C     TOTDMO=total mobile dislocation density (sum on slip systems).
C     TOTDIM=total immobile dislocation density (sum on slip systems), USELESS IN CURRENT VERSION
C     TOTDEF=total defect density (sum on slip systems and 111+100+pre).
C     TOT111=total 111 dislocation loop density (sum on slip systems).
C     TOT100=total 100 dislocation loop density (sum on slip systems).
C     TOTDLP=total dislocation loop density (sum on slip systems and 111+100).
C     TOTPRE=total defect density (sum on slip systems).
C     TLFDIS=total length of forest dislocation.
C      
C     DDMO=increment of mobile dislocation density.
C     DDIMM=increment of immobile dislocation density, USELESS IN CURRENT VERSION
C     DDF111=increment of 111 dislocation loop density.
C     DDF100=increment of 100 dislocation loop density.
C     DDFPRE=increment of precipitation density.   
C   
C     DDMODG=increment of mobile dislocation density OVER increment of increment of shear strain.
C     DDIMDG=increment of immobile dislocation density OVER increment of increment of shear strain, USELESS IN CURRENT VERSION
C     D111DG=increment of 111 dislocation loop density OVER increment of increment of shear strain.
C     D100DG=increment of 100 dislocation loop density OVER increment of increment of shear strain.
C     DPREDG=increment of precipitation density OVER increment of increment of shear strain.
C      
C     HBCKUP=H matrix backup, used to recover H matrix when there is a NAN.
C--------------------------------------------------------------------------------------------------
C***************************************************************************************************
C--------------CONTENTS OF ISV (SDV/STATEV)--------------------------------------------------------
C-- D(6,6) is the global elastic matrix, now updated every time step.
C-- CROT(3,3) is the crystal rotation matrix used to update D and calculate euler angles.
C-- IMPORTANT: DEPVAR(NSTATV) >= 27*NSLPTL+60 !
C-- STATEV(1)-STATEV(NSLPTL): current strength in slip systems
C-- STATEV(NSLPTL+1)-STATEV(2*NSLPTL): shear strain in slip systems
C-- STATEV(2*NSLPTL+1)-STATEV(3*NSLPTL): resolved shear stress in slip systems
C-- STATEV(3*NSLPTL+1)-STATEV(6*NSLPTL): current components of normals to slip planes
C-- STATEV(6*NSLPTL+1)-STATEV(9*NSLPTL): current components of slip directions
C-- STATEV(9*NSLPTL+1): total cumulative shear strain on all slip systems (sum of the absolute 
C                       values of shear strains in all slip systems)
C-- STATEV(9*NSLPTL+2): internal variable
C-- STATEV(9*NSLPTL+3)£ºnormalized equivalent plastic shear strain
C-- STATEV(9*NSLPTL+4)£ºequivalent plastic shear strain rate
C-- STATEV(10*NSLPTL+1)-STATEV(11*NSLPTL)£ºangle between [100] and slip direction
C-- STATEV(11*NSLPTL+1)-STATEV(12*NSLPTL)£ºSchmid factor of different slip system 265-289
C-- STATEV(13*NSLPTL+1)-STATEV(14*NSLPTL)£ºrotation matrix RROT(3,3)
C-- STATEV(14*NSLPTL+1)-STATEV(14*NSLPTL+36): global elastic matrix D(6,6)
C-- STATEV(14*NSLPTL+37):rotation angles ¦Ø relative to initial orientation
C-- STATEV(14*NSLPTL+38)-STATEV(14*NSLPTL+40): rotation axes (n1, n2, n3) relative to initial orientation
C-- STATEV(14*NSLPTL+41): angle of rotation of an element around RD axis
C-- STATEV(14*NSLPTL+42): angle of rotation of an element around TD axis
C-- STATEV(14*NSLPTL+43): angle of rotation of an element around ND axis
C-- STATEVS BELOW ARE USED IN DISLOCATION BASED MODEL.
c      
C-- STATEV(14*NSLPTL+44)-STATEV(15*NSLPTL+43): mobile dislocation density of each slip system
C-- STATEV(15*NSLPTL+44)-STATEV(16*NSLPTL+43): immobile dislocation density of each slip system
C-- STATEV(16*NSLPTL+44)-STATEV(17*NSLPTL+43): dislocation density of each slip system (mobile+immobile)
C-- STATEV(17*NSLPTL+44)-STATEV(18*NSLPTL+43): 111 dislocation loop density of each slip system
C-- STATEV(18*NSLPTL+44)-STATEV(19*NSLPTL+43): 100 dislocation loop density of each slip system
C-- STATEV(19*NSLPTL+44)-STATEV(20*NSLPTL+43): precipitation density of each slip system
C-- STATEV(20*NSLPTL+44)-STATEV(21*NSLPTL+43): defect density of each slip system
C-- STATEV(21*NSLPTL+44)-STATEV(22*NSLPTL+43): the effective mean free path of trapping mobile dislocations at barriers
C-- STATEV(22*NSLPTL+44)-STATEV(23*NSLPTL+43): DDMODG .................................................................
C-- STATEV(23*NSLPTL+44)-STATEV(24*NSLPTL+43): DDIMDG .................................................................
C-- STATEV(24*NSLPTL+44)-STATEV(25*NSLPTL+43): D111DG .................................................................
C-- STATEV(25*NSLPTL+44)-STATEV(26*NSLPTL+43): D100DG .................................................................
C-- STATEV(26*NSLPTL+44)-STATEV(27*NSLPTL+43): double dot product of nonschmid tensor and stress tensor     
C-- STATEV(27*NSLPTL+44)-STATEV(28*NSLPTL+44): additional parameters users may need to characterize the 
C                                           constitutive law of a single crystal

C-- STATEV(NSTATV-16): TEMP, fraction of dislocation hardening 
C-- STATEV(NSTATV-15): TEMP, fraction of non-schmid effect 
C-- STATEV(NSTATV-14): total mobile dislocation density  
C-- STATEV(NSTATV-13): total immobile dislocation density 
C-- STATEV(NSTATV-12): total dislocation density (mobile+immobile) 
C-- STATEV(NSTATV-11): total 111 dislocation loop density 
C-- STATEV(NSTATV-10): total 100 dislocation loop density 
C-- STATEV(NSTATV-9): total dislocation loop density (111+100) 
C-- STATEV(NSTATV-8): total precipitation density 
C-- STATEV(NSTATV-7): total defect density (111+100+pre) 
C-- STATEV(NSTATV-6): total line length of forrest dislocation 
C-- STATEV(NSTATV-5): maximum schmid factor among all slip systems, SMXMAX 
C-- STATEV(NSTATV-3): number of slip systems in the 1st set 
C-- STATEV(NSTATV-2): number of slip systems in the 2nd set 
C-- STATEV(NSTATV-1): number of slip systems in the 3rd set 
C-- STATEV(NSTATV)  : total number of slip systems in all sets  

C-- (2025/05/13 lbt: 在STATV中加入孔隙率，等效塑性应变)
C-- STATEV(NSTATV-30): POROS, the porosity of the material
C-- STATEV(NSTATV-29): EQVPL, the equivalent plastic strain
C-- (2025/09/22 lbt: 在STATV中加入删除单元的控制变量)
C-- STATEV(NSTATV-20): DELETE_STATE, control variable to delete the element when porosity is too high
C-- STATEV(30*NSLPTL+44)-STATEV(31*NSLPTL+44): DPORDG
C--------------------------------------------------------------------------------------------------
C***************************************************************************************************
C--------------CONTAINS OF MATERIAL PROPS----------------------------------------------------------
C  LINE OF INPUT FILES
C  LINE1  PROPS(1) - PROPS(21) -- elastic constants for a general elastic
C                               anisotropic material
C
C            isotropic   : PROPS(i)=0  for  i>2
C                          PROPS(1) -- Young's modulus
C                          PROPS(2) -- Poisson's ratio
C
C            cubic       : PROPS(i)=0  for i>3
C                          PROPS(1) -- c11
C                          PROPS(2) -- c12
C                          PROPS(3) -- c44
C
C            orthotropic : PORPS(i)=0  for  i>9
C                          PROPS(1) - PROPS(9) are D1111, D1122, D2222,
C                          D1133, D2233, D3333, D1212, D1313, D2323, 
C                          respectively, which has the same definition 
C                          as ABAQUS for orthotropic materials
C                          (see *ELASTIC card)
C
C            anisotropic : PROPS(1) - PROPS(21) are D1111, D1122, 
C                          D2222, D1133, D2233, D3333, D1112, D2212, 
C                          D3312, D1212, D1113, D2213, D3313, D1213, 
C                          D1313, D1123, D2223, D3323, D1223, D1323, 
C                          D2323, respectively, which has the same 
C                          definition as ABAQUS for anisotropic 
C                          materials (see *ELASTIC card)
C
C
C  LINE4  PROPS(25) - PROPS(56) -- parameters characterizing all slip 
C                                systems to be activated in a cubic 
C                                crystal
C
C            PROPS(25) -- number of sets of slip systems (maximum 3), 
C                         e.g. (110)[1-11] and (101)[11-1] are in the 
C                         same set of slip systems, (110)[1-11] and 
C                         (121)[1-11] belong to different sets of slip 
C                         systems
C                         (It must be a real number, e.g. 3., not 3 !)
C
C            PROPS(33) - PROPS(35) -- normal to a typical slip plane in
C                                     the first set of slip systems, 
C                                     e.g. (1 1 0)
C                                     (They must be real numbers, e.g. 
C                                      1. 1. 0., not 1 1 0 !)
C            PROPS(36) - PROPS(38) -- a typical slip direction in the 
C                                     first set of slip systems, e.g. 
C                                     [1 1 1]
C                                     (They must be real numbers, e.g. 
C                                      1. 1. 1., not 1 1 1 !)
C
C            PROPS(41) - PROPS(43) -- normal to a typical slip plane in
C                                     the second set of slip systems
C                                     (real numbers)
C            PROPS(44) - PROPS(46) -- a typical slip direction in the 
C                                     second set of slip systems
C                                     (real numbers)
C
C            PROPS(49) - PROPS(51) -- normal to a typical slip plane in
C                                     the third set of slip systems
C                                     (real numbers)
C            PROPS(52) - PROPS(54) -- a typical slip direction in the 
C                                     third set of slip systems
C                                     (real numbers)
C
C
C  LINE8 PROPS(57) - PROPS(72) -- parameters characterizing the initial 
C                                orientation of a single crystal in 
C                                global system
C            The directions in global system and directions in local 
C            cubic crystal system of two nonparallel vectors are needed
C            to determine the crystal orientation.
C
C            PROPS(57) - PROPS(59) -- [p1 p2 p3], direction of first 
C                                     vector in local cubic crystal 
C                                     system, e.g. [1 1 0]
C                                     (They must be real numbers, e.g. 
C                                      1. 1. 0., not 1 1 0 !)
C            PROPS(60) - PROPS(62) -- [P1 P2 P3], direction of first 
C                                     vector in global system, e.g. 
C                                     [2. 1. 0.]
C                                     (It does not have to be a unit 
C                                      vector)
C
C            PROPS(65) - PROPS(67) -- direction of second vector in 
C                                     local cubic crystal system (real 
C                                     numbers)
C            PROPS(68) - PROPS(70) -- direction of second vector in 
C                                     global system
C
C
C  LINE10 PROPS(73) - PROPS(96) -- parameters characterizing the visco-
C                                plastic constitutive law (shear 
C                                strain-rate vs. resolved shear 
C                                stress), e.g. a power-law relation
C
C            PROPS(73) - PROPS(80) -- parameters for the first set of 
C                                     slip systems
C            PROPS(81) - PROPS(88) -- parameters for the second set of 
C                                     slip systems
C            PROPS(89) - PROPS(96) -- parameters for the third set of 
C                                     slip systems
C
C
C  LINE13 PROPS(97) - PROPS(144)-- parameters characterizing the self-
C                                and latent-hardening laws of slip 
C                                systems (ATTENTION: USELESS IF ISDIS=1)
C
C            PROPS(97) - PROPS(104)-- self-hardening parameters for the
C                                     first set of slip systems
C            PROPS(105)- PROPS(112)-- latent-hardening parameters for 
C                                     the first set of slip systems and
C                                     interaction with other sets of 
C                                     slip systems
C
C            PROPS(113)- PROPS(120)-- self-hardening parameters for the
C                                     second set of slip systems
C            PROPS(121)- PROPS(128)-- latent-hardening parameters for 
C                                     the second set of slip systems 
C                                     and interaction with other sets 
C                                     of slip systems
C
C            PROPS(129)- PROPS(136)-- self-hardening parameters for the
C                                     third set of slip systems
C            PROPS(137)- PROPS(144)-- latent-hardening parameters for 
C                                     the third set of slip systems and
C                                     interaction with other sets of
C                                     slip systems
C
C
C  LINE19 PROPS(145)- PROPS(152)-- parameters characterizing forward time
C                                integration scheme and finite 
C                                deformation
C
C            PROPS(145) -- parameter theta controlling the implicit 
C                          integration, which is between 0 and 1
C                          0.  : explicit integration
C                          0.5 : recommended value
C                          1.  : fully implicit integration
C
C            PROPS(146) -- parameter NLGEOM controlling whether the 
C                          effect of finite rotation and finite strain 
C                          of crystal is considered,
C                          0.        : small deformation theory
C                          otherwise : theory of finite rotation and 
C                                      finite strain
C
C
C  LINE20 PROPS(153)- PROPS(160)-- parameters characterizing iteration 
C                                method
C
C            PROPS(153) -- parameter ITRATN controlling whether the 
C                          iteration method is used, 
C                          0.        : no iteration
C                          otherwise : iteration
C
C            PROPS(154) -- maximum number of iteration ITRMAX 
C
C            PROPS(155) -- absolute error of shear strains in slip 
C                          systems GAMERR
C
C      
C  LINE21 PROPS(161)- PROPS(168)-- dislocation/defect densities + material fitting
C            PROPS(161) -- DISMOBDIST, density of mobile dislocations
C            PROPS(162) -- DISIMMDIST, density of immobile dislocations
C            PROPS(163) -- reserved (passed to DISREAD as PROP(3), must be 0)
C            PROPS(164) -- reserved (passed to DISREAD as PROP(4), must be 0)
C            PROPS(165) -- reserved (passed to DISREAD as PROP(5), must be 0)
C            PROPS(166) -- DEFPREDIST, density of precipitations
C            PROPS(167) -- SIGMA0, Peierls stress (MPa)
C            PROPS(168) -- PMUL, dislocation multiplication coefficient
C  LINE22 PROPS(169)- PROPS(179)-- consolidated material parameters
C            PROPS(169) -- PDYN, dynamic recovery coefficient
C            PROPS(170) -- HRHO, forest hardening coefficient
C            PROPS(171) -- POROSITY flag (0=CT, 1=POLY)
C            PROPS(172) -- HPRE, precipitate hardening coefficient
C            PROPS(173) -- SPRE, precipitate diameter (mm)
C            PROPS(174) -- INCLUSF, inclusion volume fraction (porosity nucleation)
C            PROPS(175) -- EVALEPN, mean nucleation strain
C            PROPS(176) -- SEVLEPN, nucleation strain std dev
C  LINE23 PROPS(177)- PROPS(179)
C            PROPS(177) -- POROS0, initial porosity
C            PROPS(178) -- PORO_A, softening function steepness
C            PROPS(179) -- PORO_B, Cocks-Ashby growth coefficient
C--------------------------------------------------------------------------------------------------
C***************************************************************************************************
C--------------------------------------------------------------------------------------------------

C--- manually MODIFY HERE
C--- ELENUM and ND need to be set manually  
      Module PARBANK   
        REAL*8 TCRIT, GRAPP, TKELV, RMIM, PI
        REAL*8 ANS1, ANS2, ANS3 
        REAL*8 dHkp, Boltz, pEXP, qEXP, Voh, eeV
        REAL*8 SIGMA0, HPCOEF, GSIZE, BURGER, GMOD
        REAL*8 HRHO, HPRE, PMUL, RCAP, PDYN, PMULF
        REAL*8 PC, BRHO, BPRE, SPM
        REAL*8 RPRE, SPRE
        REAL*8 DIAA, DISS, DIGG, DIOO, DICL, DICP
        integer,parameter:: ND_g = 12
        DIMENSION RPRE(24), SPRE(24)
        REAL*8 HBCKUP, HGGBKUP, HARDM
        DIMENSION HBCKUP(63409,24,24), HGGBKUP(63409,24,24),
     2            HARDM(ND_g,ND_g)

        Real(8):: PORO_A, PORO_B, PORO_N
      End Module PARBANK
      
      
      SUBROUTINE UMAT (STRESS, STATEV, DDSDDE, SSE, SPD, SCD, RPL,
     *                 DDSDDT, DRPLDE, DRPLDT, STRAN, DSTRAN, TIME,
     *                 DTIME, TEMP, DTEMP, PREDEF, DPRED, CMNAME, NDI,
     *                 NSHR, NTENS, NSTATV, PROPS, NPROPS, COORDS,
     *                 DROT, PNEWDT, CELENT, DFGRD0, DFGRD1, NOEL, NPT,
     *                 LAYER, KSPT, KSTEP, KINC)

      USE PARBANK
      IMPLICIT NONE
c      include'aba_param.inc'
      INTEGER nprecd
      parameter (nprecd=2)
      REAL(KIND=8), EXTERNAL::FITP
C-- manually MODIFY HERE!
C-- ND = number of slip systems, must set manually
C-- ELENUM = number of elements, equals to noel in abaqus
C-- GRNUM = number of grains
C-- ISDIS = 1 USE DISLOCATION BASED
C-- DUPDT = 1 UPDATE ELASTIC MATRIX EVERY STEP
C-- MANSS = 1 will set slip system manually, use SLIPSYSNS sub
C-- NOSCHM = 1 will enable non-schmid effects
C-- IRADON = 1 will enable irradiation defects
C-- POROSITY = name of the material, used in abaqus (2025/05/13 lbt: introduce the porosity)
      INTEGER ND
      PARAMETER (ND=12) !FIXED DO NOT MODIFY ! (jlf)
      INTEGER ELENUM
      PARAMETER (ELENUM=100000)
      INTEGER GRNUM
      PARAMETER (GRNUM=100000)
      REAL*8 EPSLIM
      PARAMETER (EPSLIM=0.0D0) !1e-25
      INTEGER ISDIS
      PARAMETER (ISDIS=1) !FIXED DO NOT MODIFY
      INTEGER MANSS
      PARAMETER (MANSS=1) !FIXED DO NOT MODIFY
      INTEGER NOSCHM
      PARAMETER (NOSCHM=0)!FIXED DO NOT MODIFY
      INTEGER IRADON
      PARAMETER (IRADON=1)
      INTEGER DUPDT
      PARAMETER (DUPDT=1)
      INTEGER POROSITY

      CHARACTER(len=80) :: CMNAME
      
      Real(kind=8)::STRESS(NTENS), STATEV(NSTATV), DDSDDE(NTENS,NTENS),
     2          DDSDDT(NTENS), DRPLDE(NTENS), STRAN(NTENS),
     3          DSTRAN(NTENS), TIME(2), PREDEF(1), DPRED(1),
     4          PROPS(NPROPS), COORDS(3), DROT(3,3), DFGRD0(3,3),
     5          DFGRD1(3,3),PROPC(16),A(3)
      
      INTEGER::ISPDIR(3), ISPNOR(3), NSLIP(3), INDX(ND), ITRM(3)
      
      Real(kind=8)::SLPDIR(3,ND), SLPNOR(3,ND), SLPDEF(6,ND),
     3          SLPSPN(3,ND), DSPDIR(3,ND), DSPNOR(3,ND),
     4          DLOCAL(6,6), D(6,6), DOLD(6,6), ROTD(6,6), ROTATE(3,3),
     5          FSLIP(ND), DFDXSP(ND), DDEMSD(6,ND),
     6          H(ND,ND), DDGDDE(ND,6),
     7          DSTRES(6), DELATS(6), DSPIN(3), DVGRAD(3,3),
     8          DGAMMA(ND), DTAUSP(ND), DGSLIP(ND),
     9          WORKST(ND,ND), TERM(3,3), TRM0(3,3)
                !(lbt: 2025/07/08 add DOLD)
      
c---- USED IN NON-SCHMID EFFECTS AND ITERATIONS     
      Real(kind=8)::SLPDEF2(6,ND), SLPSPN2(3,ND), STRENS(ND),
     2          TEMPNS1(ND), TEMPNS2(ND), HARDM2(12,12),
     3          DDEMSDNS1(6,ND), DTAUNS(ND), DTAUNSOD(ND),
     4          DMD1(ND), DIMD1(ND), DISD1(ND), DF1111(ND), DF1001(ND), 
     5          DFPRE1(ND), DEFD1(ND), EFFPAT1(ND), DDMODG1(ND), 
     6          DDIMDG1(ND), D111DG1(ND), D100DG1(ND), STRENS1(ND),
     7          DISDOD(ND), DDMOOD(ND), DDIMMOD(ND), DDMODGOD(ND), 
     8          DDIMDGOD(ND),DGAMMANS(ND), DDF111DGOD(ND), 
     9          DDF100DGOD(ND), DDFPREDGOD(ND), DDF111OD(ND),
     &          DDF100OD(ND), DDFPREOD(ND)
c---- END
      Real(kind=8)::FSLIP1(ND), STRES1(6), GAMMA1(ND), TAUSP1(ND),
     2          GSLP1(ND), SPNOR1(3,ND), SPDIR1(3,ND), DDSDE1(6,6),
     3          DSOLD(6), DGAMOD(ND), DTAUOD(ND), DGSPOD(ND),
     4          DSPNRO(3,ND), DSPDRO(3,ND),ANOR(ND),ADIR(ND),
     5          DHDGDG(ND,ND),SLPNOR0(3,ND),SLPDIR0(3,ND),
     6          E_DSPIN(3,3), ANGLE1(3),ANGLE(3,4,ELENUM),RROT(3,3),
     7          CROT(3,3),RRROT(3,3),XMISROT(3,3),
     8          XRD(3), XND(3), XTD(3), OTHC(ND)
      
c---- USED IN DISLOCATONS BASED MODELS          
      Real(kind=8)::DISD(ND), DMD(ND), DIMD(ND), DEFD(ND), DF111(ND), 
     2          DF100(ND), DFPRE(ND), EFFPAT(ND), SMDMAX(ND), DDMO(ND), 
     3          DDIMM(ND), DDF111(ND), DDF100(ND), DDFPRE(ND), 
     4          DDMODG(ND), DDIMDG(ND), D111DG(ND), D100DG(ND), 
     5          DPREDG(ND), DEVSTR(6), FSLIPNEW(ND), DFDXSPNEW(ND)  
       
      REAL*8 TOTDIS, TOTDMO, TOTDIM, TOTDEF, TOT111, TOT100, 
     2       TOTDLP, TOTPRE, TLFDIS, TOTDMO1, TOTDIM1, TOTDIS1,
     3       TOT1111, TOT1001, TOTDLP1, TOTPRE1, TOTDEF1, TLFDIS1,
     4       XANGLE, HYSTR, W, TT, RONOR0, RODIR0
c---- END
      
      INTEGER NOEL, KSTEP, KINC, NOGRAIN, I, J, K, ID, IDBACK,
     2       J1, J2, I1, I2, L, NSET, NLGEOM, ITRATN, ITRMAX,
     3       NITRTN, NDI, NSLPTL, IDNOR, IDDIR, IE, IE_SW, NSHR,
     4       IDG, IJ2, NTENS, NSTATV, NPROPS, NPT, LAYER, KSPT
      
      REAL*8 PHI1, PHI, PHI2, A11, A12, A13, A21, A22, A23, A31,
     2       A32, A33, CHECK, GSHEAR, E11, E12, THETA, GAMERR,
     3       DDCMP, DEV, TERM1, DTIME, TAUSLP, GSLIP, 
     4       X, TERM2, TERM3, TERM4N, TERM4, TEMPWK, PNEWDT,
     5       ROMNOR, ROMDIR, DIRC, ANG, NORC, SMD, RESIDU, XMIS,
     6       SSE, SPD, SCD, RPL, DRPLDT, TEMP, DTEMP, CELENT


      real(8):: DPOROS, POROS, POROS0, 
     2          EQVPL, DEQVPLDT, EQVSTR, EQVSTR0
      !(2025/05/13 lbt: 增加初始空隙率，聚合孔隙率，失效孔隙率，等效空隙率, 等效塑性应变，等效)
      !(2025/09/22 lbt: 修改为Cocks-Asheby模型参数)

      real(KIND=8)::EVALEPN !(形核时基体材料的平均等效塑性应变)
      real(KIND=8)::SEVLEPN !(形核时基体材料的等效塑性应变分布的标准差)
      real(KIND=8)::INCLUSF !(形核时夹杂物的体积分数)
      
      DATA XRD/1.0D0, 0.0D0, 0.0D0/
      DATA XND/0.0D0, 0.0D0, 1.0D0/
      DATA XTD/0.0D0, 1.0D0, 0.0D0/
      REAL*8 RDX, RDY, RDZ, RD, TDX, TDY, TDZ, TD
      COMMON/CRYSPAR/ RDX, RDY, RDZ, RD, TDX, TDY, TDZ, TD 
      
      REAL*8 FGRAIN
      COMMON/GRAINDATA/FGRAIN(3,100000)
c      INCLUDE 'GEULER.for'
c      INCLUDE 'Directions.for'  ! replaced by COMMON/GRAINDATA via uexternaldb
c      INCLUDE 'ELEGRN.for'

C---PARAMETERS INPUT END, MODIFY HERE
      PI=3.141592D0
      GRAPP=0.1D0
      TCRIT=696.98D0 
      
C---MANNULLY CALCULATE!
C     TCRIT=1.60*1.602176565E-19/1.3806505E-23/LN(3.71E10/GRAPP)
C     SIGMA0=462.53*(1-SQRT(TKELV/TCRIT))
C---Non schmid parameters 
      ANS1=0.40D0 !npj Computational Material (2019) 5:109
      ANS2=0.06D0
      ANS3=0.25D0
C---Kocks parameters 
      TKELV=300.0D0 !(K)   
      dHkp=1.60D0 !(eV)
      eeV=1.602177D-7!(uuJ)
      Boltz=1.380650D-11 !(uuJ/K, Boltzmann constant)
      pEXP=0.50D0
      qEXP=20.00D0 !qexp is now ssr, m
      Voh=0.001D0 !(voh is now gammadot0, H. Lim et al. / J. Mech. Phys. Solids 74 (2015) 80¨C96)
C---Dislocation based parameters
      HPCOEF=1.0D0 !useless
      GSIZE=30.0D0 !useless
      BURGER=0.28633D-6 ! (jlf)(2025/05/11 lbt 5052Al)
      RCAP=0.0D0 !do not modify
      PC=0.5D0 !useless
      BRHO=1.0D0 !do not modify
      BPRE=1.0D0 !do not modify
c      PMUL=0.58D0 !do not modify
      PMULF=1.0D0 !do not modify
      RMIM=1.0D0
      SPM=1.5D0
c      PDYN=146.0D0
c      HRHO=0.373D0
      STATEV(NSTATV-20)=1.0D0

c      IF (NOEL==1) THEN
c          WRITE(*,*) "1"
c          WRITE(*,*) "PAUSE"
c          READ(*,*)
c      END IF
C--- All tunable parameters now read from PROPS array (replaces FIT.for and POROPROPS.for)
      SIGMA0 = PROPS(167)
      PMUL   = PROPS(168)
      PDYN   = PROPS(169)
      HRHO   = PROPS(170)
      POROSITY = NINT(PROPS(171))
      HPRE   = PROPS(172)

      IF (POROSITY.EQ.1) THEN
         INCLUSF = PROPS(174)
         EVALEPN = PROPS(175)
         SEVLEPN = PROPS(176)
         POROS0  = PROPS(177)
         PORO_A  = PROPS(178)
         PORO_B  = PROPS(179)
         PORO_N  = qEXP
      END IF

C---Parameters used in defect evolutions (precipitate only)
      DO I=1,ND
          SPRE(I)=PROPS(173)
          RPRE(I)=0.283*SPRE(I)  !(2025/10/17 lbt:useless)
      END DO
C---Parameters used in hardening matrix of different slip systems, dont modify  
      DO I=1,ND
        DO J=1,ND
             HBCKUP(NOEL,I,J)=0.0D0
             HGGBKUP(NOEL,I,J)=0.0D0
        END DO
      END DO
C--- Interaction matrix
      DO I=1,ND
          DO J=1,ND
             IF (I.EQ.J) THEN
               HARDM(I,J)=1.0D0 !(2025/05/11 lbt:0.1 to 1.0)
             ELSE
               HARDM(I,J)=1.4D0 !(2025/05/11 lbt:0.14 to 1.4)
             END IF
          END DO
      END DO
     
      
C--- full interaction matrix above   
C      DO I=1,ND
C          IMI=MOD(I,12)
C          IF (IMI.EQ.0) THEN
C              IMI=12
C          END IF
C       DO J=1,ND
C            JMJ=MOD(J,12)
C            IF (JMJ.EQ.0) THEN
C                JMJ=12
C            END IF 
C         HARDM(I,J)=HARDM2(IMI,JMJ)
C          END DO
C      END DO
C---PARAMETERS INPUT END, MODIFY HERE
     
C-- check for input error
      IF (KSTEP.EQ.1.AND.KINC.LE.1) THEN
       RD=DSQRT(PROPS(57)**2.0D0+PROPS(58)**2.0D0+PROPS(59)**2.0D0)
         IF (RD.EQ.0.0D0) THEN
            WRITE (6,*) '***ERROR*** - rolling dir = 0'
            STOP
         END IF
         RDX=PROPS(57)/RD
         RDY=PROPS(58)/RD
         RDZ=PROPS(59)/RD
         TD=DSQRT(PROPS(60)**2.0D0+PROPS(61)**2.0D0+PROPS(62)**2.0D0)
         IF (TD.EQ.0.0D0) THEN
           WRITE (6,*) '***ERROR*** - transverse dir = 0'
           STOP
         END IF
         TDX=PROPS(60)/TD
         TDY=PROPS(61)/TD
         TDZ=PROPS(62)/TD
         IF (DABS(RDX*TDX+RDY*TDY+RDZ*TDZ).GE.1.0D-3) THEN
           WRITE (6,*) '***ERROR*** - rolling dir is not normal'
           STOP
         END IF
      END IF 

C-- euler angles setting, SJQ MODIFIED!(2025/05/11 lbt:Direction.for)
       A(1)=FGRAIN(1,NOEL)
       A(2)=FGRAIN(2,NOEL)
       A(3)=FGRAIN(3,NOEL)
C-- SJQ MODIFIED END
      
       PHI1=PI/180.0D0*A(1)
       PHI=PI/180.0D0*A(2)
       PHI2=PI/180.0D0*A(3)

C-----  Transformation matrix a[ij] from the rolling, transverse, and
C     normal directions to the principal axes of the single crystal
      A11=DCOS(PHI1)*DCOS(PHI2)-DSIN(PHI1)*DSIN(PHI2)*DCOS(PHI)
      A12=DSIN(PHI1)*DCOS(PHI2)+DCOS(PHI1)*DSIN(PHI2)*DCOS(PHI)
      A13=DSIN(PHI2)*DSIN(PHI)

      A21=-DCOS(PHI1)*DSIN(PHI2)-DSIN(PHI1)*DCOS(PHI2)*DCOS(PHI)
      A22=-DSIN(PHI1)*DSIN(PHI2)+DCOS(PHI1)*DCOS(PHI2)*DCOS(PHI)
      A23=DCOS(PHI2)*DSIN(PHI)

      A31=DSIN(PHI1)*DSIN(PHI)
      A32=-DCOS(PHI1)*DSIN(PHI)
      A33=DCOS(PHI)
      
C-----  Direct cosines of two crystal base vectors, (100) and (010), in
C     the global coordinates
      PROPC(1)=1.0D0
      PROPC(2)=0.0D0
      PROPC(3)=0.0D0
      PROPC(4)=A11*RDX+A12*TDX+A13*(RDY*TDZ-RDZ*TDY)
      PROPC(5)=A11*RDY+A12*TDY+A13*(RDZ*TDX-RDX*TDZ)
      PROPC(6)=A11*RDZ+A12*TDZ+A13*(RDX*TDY-RDY*TDX)
      PROPC(9)=0.0D0
      PROPC(10)=1.0D0
      PROPC(11)=0.0D0
      PROPC(12)=A21*RDX+A22*TDX+A23*(RDY*TDZ-RDZ*TDY)
      PROPC(13)=A21*RDY+A22*TDY+A23*(RDZ*TDX-RDX*TDZ)
      PROPC(14)=A21*RDZ+A22*TDZ+A23*(RDX*TDY-RDY*TDX)


C-----  Elastic matrix in local cubic crystal system: DLOCAL
      DO J=1,6
         DO I=1,6
            DLOCAL(I,J)=0.0D0
         END DO
      END DO

      CHECK=0.0D0
      DO J=10,21
         CHECK=CHECK+DABS(PROPS(J))
      END DO

      IF (CHECK.EQ.0.0D0) THEN
         DO J=4,9
            CHECK=CHECK+DABS(PROPS(J))
         END DO

         IF (CHECK.EQ.0.0D0) THEN

            IF (PROPS(3).EQ.0.0D0) THEN

C-----  Isotropic material
               GSHEAR=PROPS(1)/2.0D0/(1.0D0+PROPS(2))
               E11=2.0D0*GSHEAR*(1.0D0-PROPS(2))/(1.0D0-2.0D0*PROPS(2))
               E12=2.0D0*GSHEAR*PROPS(2)/(1.0D0-2.0D0*PROPS(2))

               DO J=1,3
                  DLOCAL(J,J)=E11

                  DO I=1,3
                     IF (I.NE.J) DLOCAL(I,J)=E12
                  END DO

                  DLOCAL(J+3,J+3)=GSHEAR
               END DO

            ELSE

C-----  Cubic material
               DO J=1,3
                  DLOCAL(J,J)=PROPS(1)

                  DO I=1,3
                     IF (I.NE.J) DLOCAL(I,J)=PROPS(2)
                  END DO

                  DLOCAL(J+3,J+3)=PROPS(3)
               END DO
C----- SJQ MODIFIED, SET SHEAR MODULUS G
               GMOD=PROPS(3)
C----- SJQ MODIFIED END
            END IF

         ELSE

C-----  Orthotropic metarial
            DLOCAL(1,1)=PROPS(1)
            DLOCAL(1,2)=PROPS(2)
            DLOCAL(2,1)=PROPS(2)
            DLOCAL(2,2)=PROPS(3)

            DLOCAL(1,3)=PROPS(4)
            DLOCAL(3,1)=PROPS(4)
            DLOCAL(2,3)=PROPS(5)
            DLOCAL(3,2)=PROPS(5)
            DLOCAL(3,3)=PROPS(6)

            DLOCAL(4,4)=PROPS(7)
            DLOCAL(5,5)=PROPS(8)
            DLOCAL(6,6)=PROPS(9)

         END IF

      ELSE

C-----  General anisotropic material
         ID=0
         DO J=1,6
            DO I=1,J
               ID=ID+1
               DLOCAL(I,J)=PROPS(ID)
               DLOCAL(J,I)=DLOCAL(I,J)
            END DO
         END DO
      END IF

C-----  Rotation matrix: ROTATE, i.e. direction cosines of [100], [010]
C     and [001] of a cubic crystal in global system
C
      DO I=1,3
       DO J=1,3
         CROT(I,J)=0.0D0
       END DO
      END DO

      CALL ROTATION (PROPC, ROTATE)
      
C-----  Rotation matrix: ROTD to transform local elastic matrix DLOCAL
C     to global elastic matrix D
C
      DO J=1,3
         J1=1+J/3
         J2=2+J/2

         DO I=1,3
            I1=1+I/3
            I2=2+I/2

            ROTD(I,J)=ROTATE(I,J)**2.0D0
            ROTD(I,J+3)=2.0D0*ROTATE(I,J1)*ROTATE(I,J2)
            ROTD(I+3,J)=ROTATE(I1,J)*ROTATE(I2,J)
            ROTD(I+3,J+3)=ROTATE(I1,J1)*ROTATE(I2,J2)+
     2                    ROTATE(I1,J2)*ROTATE(I2,J1)

         END DO
      END DO

C-----  Elastic matrix in global system: D
C     {D} = {ROTD} * {DLOCAL} * {ROTD}transpose
C
      DO J=1,6
         DO I=1,6
            D(I,J)=0.0D0
         END DO
      END DO

      DO J=1,6
         DO I=1,J

            DO K=1,6
               DO L=1,6
                  D(I,J)=D(I,J)+DLOCAL(K,L)*ROTD(I,K)*ROTD(J,L)
               END DO
            END DO

            D(J,I)=D(I,J)

         END DO
      END DO

C-----  (lbt: 2025/07/08 add DOLD for porosity)
      IF (POROSITY.EQ.1) THEN
         DO I=1,6
            DO J=1,6
               DOLD(I,J)=D(I,J)
               D(I,J)=D(I,J)*(1.0D0-POROS0)
            END DO
         END DO
      END IF

C-----  Total number of sets of slip systems: NSET
      NSET=NINT(PROPS(25))
      IF (NSET.LT.1) THEN
         WRITE (6,*) '***ERROR - zero sets of slip systems'
         STOP
      ELSE IF (NSET.GT.3) THEN
         WRITE (6,*)
     2     '***ERROR - more than three sets of slip systems'
         STOP
      END IF

C-----  Implicit integration parameter: THETA
      THETA=PROPS(145)

C-----  Finite deformation ?
C-----  NLGEOM = 0,   small deformation theory
C       otherwise, theory of finite rotation and finite strain, Users
C     must declare "NLGEOM" in the input file, at the *STEP card
C
      IF (PROPS(146).EQ.0.0D0) THEN
         NLGEOM=0
      ELSE
         NLGEOM=1
      END IF

C-----  Iteration?
C-----  ITRATN = 0, no iteration
C       otherwise, iteration (solving increments of stresses and
C     solution dependent state variables)
C
      IF (PROPS(153).EQ.0.0D0) THEN
         ITRATN=0
      ELSE
         ITRATN=1
      END IF

      ITRMAX=NINT(PROPS(154))
      GAMERR=PROPS(155)

      NITRTN=-1

      DO I=1,NTENS
         DSOLD(I)=0.0D0
      END DO
C---ITERATION
      DO J=1,ND
         DGAMOD(J)=0.0D0
         DTAUOD(J)=0.0D0
         DGSPOD(J)=0.0D0
         DTAUNSOD(J)=0.0D0
         DDMODGOD(J)=0.0D0
         DDMOOD(J)=0.0D0
         DDIMDGOD(J)=0.0D0
         DDIMMOD(J)=0.0D0
         DISDOD(J)=0.0D0
         DDF111DGOD(J)=0.0D0
         DDF111OD(J)=0.0D0
         DDF100DGOD(J)=0.0D0
         DDF100OD(J)=0.0D0
         DDFPREDGOD(J)=0.0D0
         DDFPREOD(J)=0.0D0
         DO I=1,3
            DSPNRO(I,J)=0.0D0
            DSPDRO(I,J)=0.0D0
         END DO
      END DO

C-----  Increment of spin associated with the material element: DSPIN
C     (only needed for finite rotation)
C
      IF (NLGEOM.NE.0) THEN
         DO J=1,3
            DO I=1,3
               TERM(I,J)=DROT(J,I)
               TRM0(I,J)=DROT(J,I)
            END DO

            TERM(J,J)=TERM(J,J)+1.0D0
            TRM0(J,J)=TRM0(J,J)-1.0D0
         END DO

         CALL LUDCMP (TERM, 3, 3, ITRM, DDCMP)

         DO J=1,3
            CALL LUBKSB (TERM, 3, 3, ITRM, TRM0(1,J))
         END DO

         DSPIN(1)=TRM0(2,1)-TRM0(1,2)
         DSPIN(2)=TRM0(1,3)-TRM0(3,1)
         DSPIN(3)=TRM0(3,2)-TRM0(2,3)
      END IF

C-----  Increment of dilatational strain: DEV
      DEV=0.0D0
      DO I=1,NDI
         DEV=DEV+DSTRAN(I)
      END DO

C-----  Iteration starts (only when iteration method is used)
1000  CONTINUE

C-----  Parameter NITRTN: number of iterations
C       NITRTN = 0 --- no-iteration solution
C
      NITRTN=NITRTN+1

C-----  Check whether the current stress state is the initial state
      IF (STATEV(1).EQ.0.0D0) THEN
      if (NOEL.eq.1) then
      write(*,*) 'Initial state, Time=', Time
      end if
C-----  Initial state
C
C-----  Generating the following parameters and variables at initial
C     state:
C          Total number of slip systems in all the sets NSLPTL
C          Number of slip systems in each set NSLIP
C          Unit vectors in initial slip directions SLPDIR
C          Unit normals to initial slip planes SLPNOR
C

C---SJQ MODIFIED END      

C---MODULE INITIALIZATION BEGIN 
      DO I=1,ND
          DISD(I)=0.0D0
          DMD(I)=0.0D0
          DIMD(I)=0.0D0
          DEFD(I)=0.0D0
          DF111(I)=0.0D0
          DF100(I)=0.0D0
          DFPRE(I)=0.0D0
          EFFPAT(I)=0.0D0
          DDMO(I)=0.0D0
          DDIMM(I)=0.0D0
          DDF111(I)=0.0D0
          DDF100(I)=0.0D0
          DDFPRE(I)=0.0D0
          DDMODG(I)=0.0D0 
          DDIMDG(I)=0.0D0 
          D111DG(I)=0.0D0 
          D100DG(I)=0.0D0 
          DPREDG(I)=0.0D0 
          SMDMAX(I)=0.0D0
         
      END DO
      TOTDIS=0.0D0
      TOTDMO=0.0D0
      TOTDIM=0.0D0
      TOTDEF=0.0D0
      TOT111=0.0D0
      TOT100=0.0D0
      TOTDLP=0.0D0
      TOTPRE=0.0D0
      TLFDIS=0.0D0
C---MODULE INITIALIZATION END      
      
         IF (MANSS.EQ.1) THEN
            NSLPTL=0
            CALL SLIPSYSNS (NSLIP(1), SLPDIR(1,NSLPTL+1), 
     2           SLPNOR(1,NSLPTL+1), ROTATE, ND)
            NSLPTL=NSLPTL+NSLIP(1)
         ELSE
            NSLPTL=0
            DO I=1,NSET
            ISPNOR(1)=NINT(PROPS(25+8*I))
            ISPNOR(2)=NINT(PROPS(26+8*I))
            ISPNOR(3)=NINT(PROPS(27+8*I))

            ISPDIR(1)=NINT(PROPS(28+8*I))
            ISPDIR(2)=NINT(PROPS(29+8*I))
            ISPDIR(3)=NINT(PROPS(30+8*I))

            CALL SLIPSYS (ISPDIR, ISPNOR, NSLIP(I), SLPDIR(1,NSLPTL+1),
     2                    SLPNOR(1,NSLPTL+1), ROTATE, ND)

            NSLPTL=NSLPTL+NSLIP(I)
            END DO
         END IF
         
         IF (ND.LT.NSLPTL) THEN
            WRITE (6,*)
     2 '***ERROR - parameter ND chosen by the present user is less than
     3             the total number of slip systems NSLPTL'
            STOP
         END IF
         
C-----  Slip deformation tensor: SLPDEF (Schmid factors)
C----- About different expression of schmid factors here. 
C     Umat uses engineering shear strain, so there are no factors 0.5 in the expressions 
C     of SLPDEF(4,J)-SLPDEF(6,J) (symmetric part), which indicates the sum of two 
C     shear strains. On the other hand, SLPSPN(1,J)-(3,J) (antisymmetric part) are 
C     involved in different expressions, so there are factors 0.5.
         DO J=1,NSLPTL
            SLPDEF(1,J)=SLPDIR(1,J)*SLPNOR(1,J)
            SLPDEF(2,J)=SLPDIR(2,J)*SLPNOR(2,J)
            SLPDEF(3,J)=SLPDIR(3,J)*SLPNOR(3,J)
            SLPDEF(4,J)=SLPDIR(1,J)*SLPNOR(2,J)+SLPDIR(2,J)*SLPNOR(1,J)
            SLPDEF(5,J)=SLPDIR(1,J)*SLPNOR(3,J)+SLPDIR(3,J)*SLPNOR(1,J)
            SLPDEF(6,J)=SLPDIR(2,J)*SLPNOR(3,J)+SLPDIR(3,J)*SLPNOR(2,J)
            
            SLPDEF2(1,J)=0.0D0
            SLPDEF2(2,J)=0.0D0
            SLPDEF2(3,J)=0.0D0
            SLPDEF2(4,J)=0.0D0
            SLPDEF2(5,J)=0.0D0
            SLPDEF2(6,J)=0.0D0
         END DO
         
        IF (NLGEOM.NE.0) THEN
         DO J=1,NSLPTL
            SLPSPN(1,J)=0.5D0*(SLPDIR(1,J)*SLPNOR(2,J)-
     2                       SLPDIR(2,J)*SLPNOR(1,J))
            SLPSPN(2,J)=0.5D0*(SLPDIR(3,J)*SLPNOR(1,J)-
     2                       SLPDIR(1,J)*SLPNOR(3,J))
            SLPSPN(3,J)=0.5D0*(SLPDIR(2,J)*SLPNOR(3,J)-
     2                       SLPDIR(3,J)*SLPNOR(2,J))
            
            SLPSPN2(1,J)=0.0D0
            SLPSPN2(2,J)=0.0D0
            SLPSPN2(3,J)=0.0D0 
         END DO
        END IF
        
        IF (NOSCHM.EQ.1) THEN
           CALL NONSCHMID (NSLPTL, SLPDIR(1,1), SLPNOR(1,1), 
     2                     SLPDEF2(1,1), SLPSPN2(1,1))
        END IF

C-----  Initial value of state variables: unit normal to a slip plane
C     and unit vector in a slip direction
C
         STATEV(NSTATV)=dble(NSLPTL)
         DO I=1,NSET
            STATEV(NSTATV-4+I)=dble(NSLIP(I))
         END DO

         IDNOR=3*NSLPTL
         IDDIR=6*NSLPTL
         DO J=1,NSLPTL
           RONOR0=DSQRT(SLPNOR(1,J)*SLPNOR(1,J)+SLPNOR(2,J)*SLPNOR(2,J)
     2                +SLPNOR(3,J)*SLPNOR(3,J))
           RODIR0=DSQRT(SLPDIR(1,J)*SLPDIR(1,J)+SLPDIR(2,J)*SLPDIR(2,J)
     2                  +SLPDIR(3,J)*SLPDIR(3,J))
            DO I=1,3
               IDNOR=IDNOR+1
               STATEV(IDNOR)=SLPNOR(I,J)
               SLPNOR0(I,J)=SLPNOR(I,J)/RONOR0
               
               
               IDDIR=IDDIR+1
               STATEV(IDDIR)=SLPDIR(I,J)
               SLPDIR0(I,J)=SLPDIR(I,J)/RODIR0
              
            END DO
         END DO

         
C-----  Initial value of the current strength for all slip systems
C-----  SJQ MODIFIED: SET INITIAL ISV VALUES
        IF (ISDIS.EQ.0) THEN
c            CALL GSLPINIT (STATEV(1), NSLIP, NSLPTL, NSET, PROPS(97))
        ELSE
            CALL DISREAD (NOEL, ND, DMD(1), DIMD(1), DISD(1), DF111(1), 
     2  DF100(1), DFPRE(1), DEFD(1), EFFPAT(1), TOTDMO, TOTDIM, TOTDIS, 
     3  TOT111, TOT100, TOTDLP, TOTPRE, TOTDEF, PROPS(161), SLPDIR(1,1),
     4  SLPNOR(1,1), IRADON)
C----- Initialize dislocation ISV begin
            DO I=1,ND
               STATEV(14*NSLPTL+43+I)=DMD(I)
               STATEV(15*NSLPTL+43+I)=DIMD(I)
               STATEV(16*NSLPTL+43+I)=DISD(I)
               STATEV(17*NSLPTL+43+I)=DF111(I)
               STATEV(18*NSLPTL+43+I)=DF100(I)
               STATEV(19*NSLPTL+43+I)=DFPRE(I)
               STATEV(20*NSLPTL+43+I)=DEFD(I)
               STATEV(21*NSLPTL+43+I)=EFFPAT(I)
            END DO
            STATEV(NSTATV-14)=TOTDMO
            STATEV(NSTATV-13)=TOTDIM
            STATEV(NSTATV-12)=TOTDIS
            STATEV(NSTATV-11)=TOT111
            STATEV(NSTATV-10)=TOT100
            STATEV(NSTATV-9)=TOTDLP
            STATEV(NSTATV-8)=TOTPRE
            STATEV(NSTATV-7)=TOTDEF
            STATEV(NSTATV-6)=TLFDIS
C----- Initialize dislocation ISV end
            CALL DISGSLPINIT (STATEV(1), ND, DISD(1), DF111(1),
     2                     DF100(1), DFPRE(1), IRADON, OTHC(1))
C-----(2025/05/13 lbt: 使用孔隙率计算滑移系强度)
            IF (POROSITY.EQ.1) THEN
               CALL POROSLPINT (STATEV(1), ND, POROS0, PORO_A)
               STATEV(NSTATV-30) = POROS0
               STATEV(NSTATV-29) = 0.0D0 !(2025/05/26 lbt:初始化等效应变)
            END IF

        END IF
C-----  SJQ MODIFIED END
        
        
C-----  Initial value of shear strain in slip systems
         DO I=1,NSLPTL
            STATEV(NSLPTL+I)=0.0D0
         END DO

         STATEV(9*NSLPTL+1)=0.0D0

C-----  Initial value of the resolved shear stress in slip systems
         DO I=1,NSLPTL
            TERM1=0.0D0

            DO J=1,NTENS
               IF (J.LE.NDI) THEN
                  TERM1=TERM1+SLPDEF(J,I)*STRESS(J)
               ELSE
                  TERM1=TERM1+SLPDEF(J-NDI+3,I)*STRESS(J)
               END IF
            END DO

            STATEV(2*NSLPTL+I)=TERM1
         END DO
      
         DO I=1, 3
           DO J=1, 3
                RROT(I,J)=0.0D0
            IF(I.EQ.J)RROT(I,J)=1.0D0
           END DO
         END DO
         
         
      ELSE
      if (NOEL.eq.1) then
      write(*,*) 'Current state, Time=', Time
      end if
C-----  Current stress state
C
C-----  Copying from the array of state variables STATVE the following
C     parameters and variables at current stress state:
C          Total number of slip systems in all the sets NSLPTL
C          Number of slip systems in each set NSLIP
C          Current slip directions SLPDIR
C          Normals to current slip planes SLPNOR
C
        
         NSLPTL=NINT(STATEV(NSTATV))
         DO I=1,NSET
            NSLIP(I)=NINT(STATEV(NSTATV-4+I))
         END DO

         IDNOR=3*NSLPTL
         IDDIR=6*NSLPTL
         DO J=1,NSLPTL
            DO I=1,3
               IDNOR=IDNOR+1
               SLPNOR(I,J)=STATEV(IDNOR)
            
               
               IDDIR=IDDIR+1
               SLPDIR(I,J)=STATEV(IDDIR)
             
            END DO
         END DO
C-----   SJQ MODIFIED, COPY DATA FROM SDV
         DO I=1,ND
           DMD(I)=STATEV(14*NSLPTL+43+I)
           DIMD(I)=STATEV(15*NSLPTL+43+I)
           DISD(I)=STATEV(16*NSLPTL+43+I)
           DF111(I)=STATEV(17*NSLPTL+43+I)
           DF100(I)=STATEV(18*NSLPTL+43+I)
           DFPRE(I)=STATEV(19*NSLPTL+43+I)
           DEFD(I)=STATEV(20*NSLPTL+43+I)
           EFFPAT(I)=STATEV(21*NSLPTL+43+I)
           DDMODG(I)=STATEV(22*NSLPTL+43+I)
           DDIMDG(I)=STATEV(23*NSLPTL+43+I)
           D111DG(I)=STATEV(24*NSLPTL+43+I)
           D100DG(I)=STATEV(25*NSLPTL+43+I)
           STRENS(I)=STATEV(26*NSLPTL+43+I)
         END DO
         
         TOTDMO=STATEV(NSTATV-14)
         TOTDIM=STATEV(NSTATV-13)
         TOTDIS=STATEV(NSTATV-12)
         TOT111=STATEV(NSTATV-11)
         TOT100=STATEV(NSTATV-10)
         TOTDLP=STATEV(NSTATV-9)
         TOTPRE=STATEV(NSTATV-8)
         TOTDEF=STATEV(NSTATV-7)
         TLFDIS=STATEV(NSTATV-6)
C-----   SJQ MODIFIED END
         
C-----  Slip deformation tensor: SLPDEF (Schmid factors)
        DO J=1,NSLPTL
           SLPDEF(1,J)=SLPDIR(1,J)*SLPNOR(1,J)
           SLPDEF(2,J)=SLPDIR(2,J)*SLPNOR(2,J)
           SLPDEF(3,J)=SLPDIR(3,J)*SLPNOR(3,J)
           SLPDEF(4,J)=SLPDIR(1,J)*SLPNOR(2,J)+SLPDIR(2,J)*SLPNOR(1,J)
           SLPDEF(5,J)=SLPDIR(1,J)*SLPNOR(3,J)+SLPDIR(3,J)*SLPNOR(1,J)
           SLPDEF(6,J)=SLPDIR(2,J)*SLPNOR(3,J)+SLPDIR(3,J)*SLPNOR(2,J)
           
           SLPDEF2(1,J)=0.0D0
           SLPDEF2(2,J)=0.0D0
           SLPDEF2(3,J)=0.0D0
           SLPDEF2(4,J)=0.0D0
           SLPDEF2(5,J)=0.0D0
           SLPDEF2(6,J)=0.0D0
        END DO

        K=0
        DO I=1,3
          DO J=1,3
            K=K+1
            RROT(I,J)=STATEV(13*NSLPTL+K)
          END DO
        END DO

        DO I=1,6
        DO J=1,6
            D(I,J)=0.0D0
          END DO
      END DO
         
      IE_SW=14*NSLPTL
      IE=0
      DO I=1,6
         DO J=1,6
            IE=1+IE
c            D(I,J)=STATEV(IE_SW+IE)
            DOLD(I,J)=STATEV(IE_SW+IE)
c            !(lbt:2025/07/08 引入孔隙率对于刚度矩阵的影响)(2025/09/22 不考虑了)
c            IF (POROSITY.EQ.1) THEN
c               D(I,J)=DOLD(I,J)*(1.0D0-POROS)
            D(I,J)=DOLD(I,J)
c            END IF
         ENDDO
      ENDDO

      END IF

C-----  Slip spin tensor: SLPSPN (only needed for finite rotation)
      IF (NLGEOM.NE.0) THEN
         DO J=1,NSLPTL
            SLPSPN(1,J)=0.5D0*(SLPDIR(1,J)*SLPNOR(2,J)-
     2                       SLPDIR(2,J)*SLPNOR(1,J))
            SLPSPN(2,J)=0.5D0*(SLPDIR(3,J)*SLPNOR(1,J)-
     2                       SLPDIR(1,J)*SLPNOR(3,J))
            SLPSPN(3,J)=0.5D0*(SLPDIR(2,J)*SLPNOR(3,J)-
     2                       SLPDIR(3,J)*SLPNOR(2,J))
            
            SLPSPN2(1,J)=0.0D0
            SLPSPN2(2,J)=0.0D0
            SLPSPN2(3,J)=0.0D0     
         END DO
      END IF


C-----  Double dot product of elastic moduli tensor with the slip
C     deformation tensor (Schmid factors) plus, only for finite
C     rotation, the dot product of slip spin tensor with the stress:
C     DDEMSD
C

      DO J=1,NSLPTL
         DO I=1,6
            DDEMSD(I,J)=0.0D0
            DO K=1,6
               DDEMSD(I,J)=DDEMSD(I,J)+D(K,I)*SLPDEF(K,J)
            END DO
         END DO
      END DO

      IF (NLGEOM.NE.0) THEN
         DO J=1,NSLPTL

            DDEMSD(4,J)=DDEMSD(4,J)-SLPSPN(1,J)*STRESS(1)
            DDEMSD(5,J)=DDEMSD(5,J)+SLPSPN(2,J)*STRESS(1)

            IF (NDI.GT.1) THEN
               DDEMSD(4,J)=DDEMSD(4,J)+SLPSPN(1,J)*STRESS(2)
               DDEMSD(6,J)=DDEMSD(6,J)-SLPSPN(3,J)*STRESS(2)
            END IF

            IF (NDI.GT.2) THEN
               DDEMSD(5,J)=DDEMSD(5,J)-SLPSPN(2,J)*STRESS(3)
               DDEMSD(6,J)=DDEMSD(6,J)+SLPSPN(3,J)*STRESS(3)
            END IF

            IF (NSHR.GE.1) THEN
               DDEMSD(1,J)=DDEMSD(1,J)+SLPSPN(1,J)*STRESS(NDI+1)
               DDEMSD(2,J)=DDEMSD(2,J)-SLPSPN(1,J)*STRESS(NDI+1)
               DDEMSD(5,J)=DDEMSD(5,J)-SLPSPN(3,J)*STRESS(NDI+1)
               DDEMSD(6,J)=DDEMSD(6,J)+SLPSPN(2,J)*STRESS(NDI+1)
            END IF

            IF (NSHR.GE.2) THEN
               DDEMSD(1,J)=DDEMSD(1,J)-SLPSPN(2,J)*STRESS(NDI+2)
               DDEMSD(3,J)=DDEMSD(3,J)+SLPSPN(2,J)*STRESS(NDI+2)
               DDEMSD(4,J)=DDEMSD(4,J)+SLPSPN(3,J)*STRESS(NDI+2)
               DDEMSD(6,J)=DDEMSD(6,J)-SLPSPN(1,J)*STRESS(NDI+2)
            END IF

            IF (NSHR.EQ.3) THEN
               DDEMSD(2,J)=DDEMSD(2,J)+SLPSPN(3,J)*STRESS(NDI+3)
               DDEMSD(3,J)=DDEMSD(3,J)-SLPSPN(3,J)*STRESS(NDI+3)
               DDEMSD(4,J)=DDEMSD(4,J)-SLPSPN(2,J)*STRESS(NDI+3)
               DDEMSD(5,J)=DDEMSD(5,J)+SLPSPN(1,J)*STRESS(NDI+3)
            END IF

         END DO
      END IF


C-----  Shear strain-rate in a slip system at the start of increment:
C     FSLIP, and its derivative: DFDXSP
C
        CALL STRAINRATE (NOSCHM, STATEV(2*NSLPTL+1), STATEV(1),
     2            NSLPTL, FSLIP(1), DFDXSP(1),STATEV(14*NSLPTL+44),
     3            STATEV(21*NSLPTL+44), STATEV(26*NSLPTL+44),EPSLIM)

C---------------------------- (2025/05/23 lbt) ------------------------------
C---- (2025/05/23 lbt: 计算平均应力、偏应力、等效应力、等效塑性应变率、
C     等效塑性应变、基体材料的流动应力)
C     平均应力HYSTR
      IF (POROSITY.EQ.1) THEN      
      HYSTR=0.0D0
      DO I=1,NDI
        HYSTR=HYSTR+STRESS(I)
      END DO
      HYSTR=HYSTR/3.0D0
C     偏应力DEVSTR      
      DO I=1,6
        DEVSTR(I)=0.0D0
      END DO 
      DO I=1, NDI
        DEVSTR(I)=STRESS(I)-HYSTR
      END DO
      IF (NDI.LT.3)THEN
       DO I=NDI+1, 3
        DEVSTR(I)=0.0D0-HYSTR
       END DO
      END IF
      DO I=1, NSHR
       DEVSTR(3+I)=STRESS(NDI+I)
      END DO
C     等效应力EQVSTR
      EQVSTR=0.0D0
      DO I=1,6
        EQVSTR=EQVSTR+DEVSTR(I)*DEVSTR(I)
      END DO
      EQVSTR=DSQRT(3.0D0*EQVSTR/2.0D0)
      IF (noel==1) then
         write(6,*) 'Current state, Time=', Time
         write(6,*) 'EQVSTR=', EQVSTR
         write(6,*) 'TAU=', STATEV(2*NSLPTL+1)
         X = STATEV(2*NSLPTL+1)/EQVSTR
         write(6,*) 'X=', X
         write(6,*) "STATV_PORO=", STATEV(NSTATV-30)
         write(6,*) "STATV_EQVPL=", STATEV(NSTATV-29)
      END IF
C     等效塑性应变率DEQVPLDT     
      IDG=1
      W=0.0D0
      DEQVPLDT=0.0D0
      DO I=1,NSLPTL
        W=W+STATEV(2*NSLPTL+IDG)*FSLIP(IDG)
        IDG=IDG+1
      END DO
      IF(EQVSTR.NE.0.0D0) DEQVPLDT=W/EQVSTR !(2025/05/23 lbt: GAMDOT0 to DEQVPLDT)
C     等效塑性应变EQVPL
      EQVPL=STATEV(NSTATV-29)
C     孔隙率POROS
      POROS=STATEV(NSTATV-30)
C     基体材料的流动应力
      W = 0.0D0
      CALL CALC_WEAK_FUNCTION(W, POROS, PORO_A)
      EQVSTR0=EQVSTR/W
      END IF    
C---------------------------- (2025/05/23 lbt) ------------------------------

C-----  Self- and latent-hardening laws
C----- SJQ MODIFIED, DISLOCATION BASED HARDENING LAWS.
      IF (ISDIS.EQ.0) THEN
! CALL LATENTHARDEN (STATEV(NSLPTL+1), STATEV(2*NSLPTL+1),
!2                   STATEV(1), STATEV(9*NSLPTL+1), NSLIP, NSLPTL,
!3                   NSET, H(1,1), PROPS(97), ND, KINC)
      ELSE
      CALL DISHARD(H(1,1), NOEL, ND, DISD(1), DF111(1), D111DG(1), 
     2  DF100(1), D100DG(1), DFPRE(1), DPREDG(1), DDMODG(1), 
     3  DDIMDG(1), IRADON, OTHC(1))
C----- (2025/05/13 lbt: 使用孔隙率修正硬化矩阵)
         IF (POROSITY.EQ.1) THEN
            CALL POROHARD (H(1,1), ND, POROS, EQVSTR, HYSTR, EQVPL,
     2           STATEV(2*NSLPTL+1), STATEV(1), PORO_N, 
     3           EVALEPN, SEVLEPN, INCLUSF, PORO_A, PORO_B,
     4           STATEV(30*NSLPTL+44))
         END IF
      END IF

C-----  LU decomposition to solve the increment of shear strain in a
C     slip system
C
      TERM1=THETA*DTIME
      DO I=1,NSLPTL
         IF (NOSCHM.EQ.1) THEN
           TAUSLP=STATEV(2*NSLPTL+I)-(STATEV(I)-SIGMA0)
           GSLIP=SIGMA0-STATEV(26*NSLPTL+43+I)
         ELSE
           TAUSLP=STATEV(2*NSLPTL+I)
           GSLIP=STATEV(I)
         END IF
         
C         IF (TAUSLP.LE.0.0D0) THEN !(lbt:2025/05/24: 取消tau的非负性)
C             TAUSLP=0.0D0
C         END IF
         
C         IF((NOEL.EQ.9637).AND.(I.EQ.1)) THEN 
C             write(*,*) 'TAUSLP  GSLIP, NSS'
C             write(*,*) TAUSLP, GSLIP, STATEV(26*NSLPTL+43+I)
C         END IF
         X=TAUSLP/GSLIP
c         IF (X.LE.0.0D0) THEN!(lbt:2025/05/11: 取消X的非负性)
c           X=EPSLIM
c         ELSE 
c             IF (ISNAN(X)) THEN
c                 X=1.0D0-EPSLIM
c             END IF
c         END IF
         TERM2=TERM1*DFDXSP(I)/GSLIP
         TERM3=-TERM1*X*DFDXSP(I)/GSLIP
         
         DO J=1,NSLPTL
            
            TERM4N=0.0D0 
            IF (NOSCHM.EQ.1) THEN
               DO K=1,6
               TERM4N=TERM4N+DDEMSDNS1(K,I)*SLPDEF(K,J)
               END DO
            ELSE
               TERM4N=0.0D0  
            END IF
            
            TERM4=0.0D0
            DO K=1,6
                  TERM4=TERM4+DDEMSD(K,I)*SLPDEF(K,J)
            END DO 
            
            TEMPWK=-TERM3*TERM4N+TERM2*TERM4+H(I,J)*TERM3
            IF (ISNAN(TEMPWK)) THEN
               PNEWDT=0.1D0
            ELSE
               WORKST(I,J)=TEMPWK
            END IF
            IF (NITRTN.GT.0) THEN
C               TEMPWK=WORKST(I,J)+TERM3*DHDGDG(I,J)
              IF (ISNAN(TEMPWK)) THEN
                PNEWDT=0.1D0
              ELSE
                WORKST(I,J)=TEMPWK
              END IF
            END IF
         END DO
         WORKST(I,I)=WORKST(I,I)+1.0D0
      END DO
C      WRITE (6,*) 'WORKST', WORKST
      
      CALL LUDCMP (WORKST, NSLPTL, ND, INDX, DDCMP)

C-----  Increment of shear strain in a slip system: DGAMMA
      TERM1=THETA*DTIME
      DO I=1,NSLPTL
         IF (NITRTN.EQ.0) THEN
            IF (NOSCHM.EQ.1) THEN
              TAUSLP=STATEV(2*NSLPTL+I)-(STATEV(I)-SIGMA0)
              GSLIP=SIGMA0-STATEV(26*NSLPTL+43+I)
            ELSE
              TAUSLP=STATEV(2*NSLPTL+I)
              GSLIP=STATEV(I)
            END IF
            
c           IF (TAUSLP.LE.0.0D0) THEN!(lbt:2025/06/21: 取消TAUSLP的非负性)
c            TAUSLP=0.0D0
c            END IF
            
            X=TAUSLP/GSLIP
c            IF (X.LE.0.0D0) THEN!(lbt:2025/05/11: 取消X的非负性)
c              X=EPSLIM
c            ELSE 
c              IF (ISNAN(X)) THEN
c                 X=1.0D0-EPSLIM
c              END IF
c            END IF
            TERM2=TERM1*DFDXSP(I)/GSLIP
            TERM3=-TERM1*X*DFDXSP(I)/GSLIP
            
            DGAMMA(I)=0.0D0
            DO J=1,NDI
                 DGAMMA(I)=DGAMMA(I)+DDEMSD(J,I)*DSTRAN(J)
            END DO

            IF (NSHR.GT.0) THEN
               DO J=1,NSHR
                   DGAMMA(I)=DGAMMA(I)+DDEMSD(J+3,I)*DSTRAN(J+NDI)
               END DO
            END IF
            
            IF (NOSCHM.EQ.1) THEN
              DGAMMANS(I)=0.0D0
              DO J=1,NDI
                DGAMMANS(I)=DGAMMANS(I)+DDEMSDNS1(J,I)*DSTRAN(J)
              END DO
              IF (NSHR.GT.0) THEN
                DO J=1,NSHR
                  DGAMMANS(I)=DGAMMANS(I)+DDEMSDNS1(J+3,I)*DSTRAN(J+NDI)
                END DO
              END IF
            END IF 
             
            IF (NOSCHM.EQ.1) THEN
              DGAMMA(I)=DGAMMA(I)*TERM2-DGAMMANS(I)*TERM3+FSLIP(I)*DTIME
            ELSE
              DGAMMA(I)=DGAMMA(I)*TERM2+FSLIP(I)*DTIME
            END IF
            
         ELSE
            DGAMMA(I)=TERM1*(FSLIP(I)-FSLIP1(I))+FSLIP1(I)*DTIME
     2                -DGAMOD(I)
         END IF
      END DO

      CALL LUBKSB (WORKST, NSLPTL, ND, INDX, DGAMMA)

      DO I=1,NSLPTL
         DGAMMA(I)=DGAMMA(I)+DGAMOD(I)
      END DO
      
      
C-----  Update the shear strain in a slip system: STATEV(NSLPTL+1) -
C     STATEV(2*NSLPTL)
C
      DO I=1,NSLPTL
         STATEV(NSLPTL+I)=STATEV(NSLPTL+I)+DGAMMA(I)-DGAMOD(I)
      END DO
      
c      if (mod(kinc,100).eq.0)then
c        DO I=1,NSLPTL
c         write(6,*)I,STATEV(NSLPTL+I)
c        END DO 
c      end if
        
C-----  Increment of current strength in a slip system: DGSLIP
      DO I=1,NSLPTL
         DGSLIP(I)=0.0D0
         DO J=1,NSLPTL
C           DGSLIP(I)=DGSLIP(I)+H(I,J)*DABS(DGAMMA(J))
            DGSLIP(I)=DGSLIP(I)+H(I,J)*DGAMMA(J) !(2025/06/12 lbt: 取消DABS)
         END DO
      END DO

C-----  Update the current strength in a slip system: STATEV(1) -
C     STATEV(NSLPTL)
C
      DO I=1,NSLPTL
         STATEV(I)=STATEV(I)+DGSLIP(I)-DGSPOD(I)
      END DO
      
C-----  Increment of strain associated with lattice stretching: DELATS
      DO J=1,6
         DELATS(J)=0.0D0
      END DO

      DO J=1,3
         IF (J.LE.NDI) DELATS(J)=DSTRAN(J)
         DO I=1,NSLPTL
            DELATS(J)=DELATS(J)-SLPDEF(J,I)*DGAMMA(I)
         END DO
      END DO

      DO J=1,3
         IF (J.LE.NSHR) DELATS(J+3)=DSTRAN(J+NDI)
         DO I=1,NSLPTL
            DELATS(J+3)=DELATS(J+3)-SLPDEF(J+3,I)*DGAMMA(I)
         END DO
      END DO

C-----  Increment of deformation gradient associated with lattice
C     stretching in the current state, i.e. the velocity gradient
C     (associated with lattice stretching) times the increment of time:
C     DVGRAD (only needed for finite rotation)
C
      IF (NLGEOM.NE.0) THEN
         DO J=1,3
            DO I=1,3
               IF (I.EQ.J) THEN
                  DVGRAD(I,J)=DELATS(I)
               ELSE
                  DVGRAD(I,J)=DELATS(I+J+1)
               END IF
            END DO
         END DO

         DO J=1,3
            DO I=1,J
               IF (J.GT.I) THEN
                  IJ2=I+J-2
                  IF (MOD(IJ2,2).EQ.1) THEN
                     TERM1=1.0D0
                  ELSE
                     TERM1=-1.0D0
                  END IF

                  DVGRAD(I,J)=DVGRAD(I,J)+TERM1*DSPIN(IJ2)
                  DVGRAD(J,I)=DVGRAD(J,I)-TERM1*DSPIN(IJ2)

                  DO K=1,NSLPTL
                     DVGRAD(I,J)=DVGRAD(I,J)-TERM1*DGAMMA(K)*
     2                                       SLPSPN(IJ2,K)
                     DVGRAD(J,I)=DVGRAD(J,I)+TERM1*DGAMMA(K)*
     2                                       SLPSPN(IJ2,K)
                  END DO
               END IF

            END DO
         END DO

      END IF

C-----  Increment of resolved shear stress in a slip system: DTAUSP
      DO I=1,NSLPTL
         DTAUSP(I)=0.0D0
         DO J=1,6
            DTAUSP(I)=DTAUSP(I)+DDEMSD(J,I)*DELATS(J)
         END DO
      END DO

C-----  Update the resolved shear stress in a slip system:
C     STATEV(2*NSLPTL+1) - STATEV(3*NSLPTL)
C
      DO I=1,NSLPTL
         STATEV(2*NSLPTL+I)=STATEV(2*NSLPTL+I)+DTAUSP(I)-DTAUOD(I)
      END DO
      
C-----  Update the ns shear stress in a slip system:
      IF (NOSCHM.EQ.1) THEN
        DO I=1,NSLPTL
          DTAUNS(I)=0.0D0
          DO J=1,6
            DTAUNS(I)=DTAUNS(I)+DDEMSDNS1(J,I)*DELATS(J)
          END DO
        END DO
        DO I=1,NSLPTL
         STATEV(26*NSLPTL+43+I)=STATEV(26*NSLPTL+43+I)+DTAUNS(I)-
     2                          DTAUNSOD(I)
        END DO
      END IF
C-----  Increment of stress: DSTRES
      IF (NLGEOM.EQ.0) THEN
         DO I=1,NTENS
            DSTRES(I)=0.0D0
         END DO
      ELSE
         DO I=1,NTENS
            DSTRES(I)=-STRESS(I)*DEV
         END DO
      END IF

      DO I=1,NDI
         DO J=1,NDI
            DSTRES(I)=DSTRES(I)+D(I,J)*DSTRAN(J)
         END DO

         IF (NSHR.GT.0) THEN
            DO J=1,NSHR
               DSTRES(I)=DSTRES(I)+D(I,J+3)*DSTRAN(J+NDI)
            END DO
         END IF

         DO J=1,NSLPTL
           
              DSTRES(I)=DSTRES(I)-DDEMSD(I,J)*DGAMMA(J)
       
         END DO
      END DO

      IF (NSHR.GT.0) THEN
         DO I=1,NSHR

            DO J=1,NDI
               DSTRES(I+NDI)=DSTRES(I+NDI)+D(I+3,J)*DSTRAN(J)
            END DO

            DO J=1,NSHR
               DSTRES(I+NDI)=DSTRES(I+NDI)+D(I+3,J+3)*DSTRAN(J+NDI)
            END DO

            DO J=1,NSLPTL
              
                 DSTRES(I+NDI)=DSTRES(I+NDI)-DDEMSD(I+3,J)*DGAMMA(J)
              
            END DO

         END DO
      END IF

C-----  Update the stress: STRESS
      DO I=1,NTENS
         STRESS(I)=STRESS(I)+DSTRES(I)-DSOLD(I)
      END DO
      
      DO I=1, NSLPTL
       ANOR(I)=0.0D0
       ADIR(I)=0.0D0
      END DO 
      IF (NLGEOM.NE.0) THEN
         DO J=1,NSLPTL
            DO I=1,3
               DSPNOR(I,J)=0.0D0
               DSPDIR(I,J)=0.0D0

               DO K=1,3
                  DSPNOR(I,J)=DSPNOR(I,J)-SLPNOR(K,J)*DVGRAD(K,I)
                  DSPDIR(I,J)=DSPDIR(I,J)+SLPDIR(K,J)*DVGRAD(I,K)
               END DO

            END DO
         END DO

C-----  Update the normal to a slip plane and a slip direction (only
C     needed for finite rotation)
C
      
         IDNOR=3*NSLPTL
         IDDIR=6*NSLPTL
         DO J=1,NSLPTL
            DO I=1,3
               IDNOR=IDNOR+1
               STATEV(IDNOR)=STATEV(IDNOR)+DSPNOR(I,J)-DSPNRO(I,J)

               IDDIR=IDDIR+1
               STATEV(IDDIR)=STATEV(IDDIR)+DSPDIR(I,J)-DSPDRO(I,J)
            END DO
          
           ROMNOR=DSQRT(STATEV(IDNOR-2)*STATEV(IDNOR-2)+STATEV(IDNOR-1)*
     2                    STATEV(IDNOR-1)+STATEV(IDNOR)*STATEV(IDNOR))
         
           ROMDIR=DSQRT(STATEV(IDDIR-2)*STATEV(IDDIR-2)+STATEV(IDDIR-1)*
     2                  STATEV(IDDIR-1)+STATEV(IDDIR)*STATEV(IDDIR))
     
!-----¸÷»¬ÒÆÏµµÄ»¬ÒÆÏß·½ÏòÓë¼ôÇÐ·½Ïò1,0,0µÄ¼Ð½Ç
         DIRC=(STATEV(IDDIR-2)*0.0D0+STATEV(IDDIR-1)*0.0D0+
     2           STATEV(IDDIR)*1.0D0)/ROMDIR
         ANG=DACOS(DIRC)*180.0D0/PI
         STATEV(10*NSLPTL+J)=ANG
!------¸÷»¬ÒÆÏµµÄSchmidÒò×Ó,SJQ MODIFIED       
         NORC=(STATEV(IDNOR-2)*0.0D0+STATEV(IDNOR-1)*0.0D0+
     2             STATEV(IDNOR)*1.0D0)/ROMNOR
         SMD=DSQRT(1.0D0-NORC*NORC)*DIRC
         STATEV(11*NSLPTL+J)=SMD
        END DO
      END IF
      
C----- SJQ MODIFIED, EVOLUTION EQUATIONS
C--- ITERATION
      IF (ISDIS.EQ.1) THEN
          CALL EVOLUTION(ND,DF111(1),DMD(1),D111DG(1),DDF111(1),
     2  DGAMMA(1),DF100(1),D100DG(1),DDF100(1),DFPRE(1),DPREDG(1),
     3  DDFPRE(1),EFFPAT(1),DDMODG(1),DDMO(1),DIMD(1),DDIMDG(1),
     4  DDIMM(1),DISD(1),DEFD(1),TOTDMO,TOTDIM,TOTDIS,TOT111,TOT100,
     5  TOTDLP,TOTPRE,TOTDEF,SLPDIR(1,1), SLPNOR(1,1), IRADON, 
     6  DDMOOD(1),DDIMMOD(1),DDF111OD(1),DDF100OD(1),DDFPREOD(1))
C-----UPDATE DISLOCATION SDV
C          IF (KINC.GT.300) THEN
C            DO I=1,NSLPTL
C               TPUD1=ABS(DMD(I)-STATEV(14*NSLPTL+43+I))/
C     2               STATEV(14*NSLPTL+43+I)
C               TPUD2=ABS(DIMD(I)-STATEV(15*NSLPTL+43+I))/
C     2               STATEV(15*NSLPTL+43+I)
C               IF ((TPUD1.GT.0.1).OR.(TPUD2.GT.0.1)) THEN
C                   !WRITE(*,*) 'WARNING! PNEWDT=0.5'
C                   PNEWDT=0.5
C               END IF
C            END DO
C          END IF
          DO I=1,NSLPTL
               STATEV(14*NSLPTL+43+I)=DMD(I)
               STATEV(15*NSLPTL+43+I)=DIMD(I)
               STATEV(16*NSLPTL+43+I)=DISD(I)
               STATEV(17*NSLPTL+43+I)=DF111(I)
               STATEV(18*NSLPTL+43+I)=DF100(I)
               STATEV(19*NSLPTL+43+I)=DFPRE(I)
               STATEV(20*NSLPTL+43+I)=DEFD(I)
               STATEV(21*NSLPTL+43+I)=EFFPAT(I)
               STATEV(22*NSLPTL+43+I)=DDMODG(I)
               STATEV(23*NSLPTL+43+I)=DDIMDG(I)
               STATEV(24*NSLPTL+43+I)=D111DG(I)
               STATEV(25*NSLPTL+43+I)=D100DG(I)
               SMDMAX(I)=STATEV(11*NSLPTL+I)
          END DO
          STATEV(NSTATV-14)=TOTDMO
          STATEV(NSTATV-13)=TOTDIM
          STATEV(NSTATV-12)=TOTDIS
          STATEV(NSTATV-11)=TOT111
          STATEV(NSTATV-10)=TOT100
          STATEV(NSTATV-9)=TOTDLP
          STATEV(NSTATV-8)=TOTPRE
          STATEV(NSTATV-7)=TOTDEF
          STATEV(NSTATV-6)=TLFDIS
          STATEV(NSTATV-5)=MAXVAL(SMDMAX)
C-----UPDATE DISLOCATION SDV END
      END IF
C----- SJQ MODIFIED END

C-----  Update the state variables

C---------------------------- (2025/05/24 lbt) ------------------------------
C-----  !(2025/05/24 lbt: 更新等效塑性应变与孔隙率)
      IF (POROSITY.EQ.1) THEN
      CALL POROEVOL(DGAMMA(1), ND, POROS, EQVPL, EQVSTR, 
     2    STATEV(2*NSLPTL+1), STATEV(30*NSLPTL+44) )
C-----  !(2025/05/24 lbt: 更新等效塑性应变率)
      STATEV(NSTATV-29)=EQVPL
      STATEV(NSTATV-30)=POROS
      IF (NOEL.EQ.1) THEN
         write(6,*) 'DGAMMA', DGAMMA(1), DGAMMA(2), DGAMMA(3) 
         write(6,*) 'DGAMMA', DGAMMA(4), DGAMMA(5), DGAMMA(6)
         write(6,*) 'DGAMMA', DGAMMA(7), DGAMMA(8), DGAMMA(9)
         write(6,*) 'DGAMMA', DGAMMA(10), DGAMMA(11), DGAMMA(12)
         write(6,*) 'EQVPL, POROS', EQVPL, POROS
         write(6,*) "STATV_PORO=", STATEV(NSTATV-30)
         write(6,*) "STATV_EQVPL=", STATEV(NSTATV-29)
         WRITE(6,*) ' '
      END IF
      END IF
C---------------------------- (2025/05/24 ) ------------------------------

C-----  Derivative of shear strain increment in a slip system w.r.t.
C     strain increment: DDGDDE
C
      IF (NOSCHM.EQ.1) THEN
          DO I=1,NSLPTL
               TEMPNS1(I)=(STATEV(I)-SIGMA0)/STATEV(I)
               TEMPNS2(I)=STATEV(26*NSLPTL+43+I)/STATEV(I)
          END DO
          STATEV(NSTATV-16)=MAXVAL(TEMPNS1)
          STATEV(NSTATV-15)=MAXVAL(TEMPNS2)
      END IF
      
      TERM1=THETA*DTIME
      DO I=1,NTENS
         DO J=1,NSLPTL
            IF (NOSCHM.EQ.1)THEN
              TAUSLP=STATEV(2*NSLPTL+J)-(STATEV(J)-SIGMA0)
              GSLIP=SIGMA0-STATEV(26*NSLPTL+43+I)
            ELSE
              TAUSLP=STATEV(2*NSLPTL+J)
              GSLIP=STATEV(J)
            END IF
            
C           IF (TAUSLP.LE.0.0D0) THEN!(lbt:2025/05/24: 取消tau的非负性)
C           TAUSLP=0.0D0
C           END IF
            
            X=TAUSLP/GSLIP
c            IF (X.LE.0.0D0) THEN!(lbt:2025/05/11: 取消X的非负性)
c              X=EPSLIM
c            ELSE 
c              IF (ISNAN(X)) THEN
c                X=1.0D0-EPSLIM
c              END IF
c            END IF
            TERM2=TERM1*DFDXSP(J)/GSLIP
            IF (I.LE.NDI) THEN
               DDGDDE(J,I)=TERM2*DDEMSD(I,J)
            ELSE
               DDGDDE(J,I)=TERM2*DDEMSD(I-NDI+3,J)
            END IF
         END DO

         CALL LUBKSB (WORKST, NSLPTL, ND, INDX, DDGDDE(1,I))

      END DO

C-----  Derivative of stress increment w.r.t. strain increment, i.e.
C     Jacobian matrix
C
C-----  Jacobian matrix: elastic part
      DO J=1,NTENS
         DO I=1,NTENS
            DDSDDE(I,J)=0.0D0
         END DO
      END DO

      DO J=1,NDI
         DO I=1,NDI
            DDSDDE(I,J)=D(I,J)
            IF (NLGEOM.NE.0) DDSDDE(I,J)=DDSDDE(I,J)-STRESS(I)
         END DO
      END DO

      IF (NSHR.GT.0) THEN
         DO J=1,NSHR
            DO I=1,NSHR
               DDSDDE(I+NDI,J+NDI)=D(I+3,J+3)
            END DO

            DO I=1,NDI
               DDSDDE(I,J+NDI)=D(I,J+3)
               DDSDDE(J+NDI,I)=D(J+3,I)
               IF (NLGEOM.NE.0)
     2            DDSDDE(J+NDI,I)=DDSDDE(J+NDI,I)-STRESS(J+NDI)
            END DO
         END DO
      END IF

C-----  Jacobian matrix: plastic part (slip)
      DO J=1,NDI
         DO I=1,NDI
            DO K=1,NSLPTL
              
                DDSDDE(I,J)=DDSDDE(I,J)-DDEMSD(I,K)*DDGDDE(K,J)
             
            END DO
         END DO
      END DO

      IF (NSHR.GT.0) THEN
         DO J=1,NSHR

            DO I=1,NSHR
               DO K=1,NSLPTL
                
                   DDSDDE(I+NDI,J+NDI)=DDSDDE(I+NDI,J+NDI)-
     2                                DDEMSD(I+3,K)*DDGDDE(K,J+NDI)
                
               END DO
            END DO

            DO I=1,NDI
               DO K=1,NSLPTL
               
                  DDSDDE(I,J+NDI)=DDSDDE(I,J+NDI)-
     2                            DDEMSD(I,K)*DDGDDE(K,J+NDI)
                  DDSDDE(J+NDI,I)=DDSDDE(J+NDI,I)-
     2                            DDEMSD(J+3,K)*DDGDDE(K,I)
                
               END DO
            END DO

         END DO
      END IF

      IF (ITRATN.NE.0) THEN
         DO J=1,NTENS
            DO I=1,NTENS
               DDSDDE(I,J)=DDSDDE(I,J)/(1.0D0+DEV)
            END DO
         END DO
      END IF

C-----  Iteration ?
      IF (ITRATN.NE.0) THEN

C-----  Save solutions (without iteration):
C            Shear strain-rate in a slip system FSLIP1
C            Current strength in a slip system GSLP1
C            Shear strain in a slip system GAMMA1
C            Resolved shear stress in a slip system TAUSP1
C            Normal to a slip plane SPNOR1
C            Slip direction SPDIR1
C            Stress STRES1
C            Jacobian matrix DDSDE1
C
         IF (NITRTN.EQ.0) THEN
            TOTDMO1=STATEV(NSTATV-14)
            TOTDIM1=STATEV(NSTATV-13)
            TOTDIS1=STATEV(NSTATV-12)
            TOT1111=STATEV(NSTATV-11)
            TOT1001=STATEV(NSTATV-10)
            TOTDLP1=STATEV(NSTATV-9)
            TOTPRE1=STATEV(NSTATV-8)
            TOTDEF1=STATEV(NSTATV-7)
            TLFDIS1=STATEV(NSTATV-6)
            
            IDNOR=3*NSLPTL
            IDDIR=6*NSLPTL
            DO J=1,NSLPTL
               FSLIP1(J)=FSLIP(J)
               GSLP1(J)=STATEV(J)
               GAMMA1(J)=STATEV(NSLPTL+J)
               TAUSP1(J)=STATEV(2*NSLPTL+J)
               DMD1(J)=STATEV(14*NSLPTL+43+J)
               DIMD1(J)=STATEV(15*NSLPTL+43+J)
               DISD1(J)=STATEV(16*NSLPTL+43+J)
               DF1111(J)=STATEV(17*NSLPTL+43+J)
               DF1001(J)=STATEV(18*NSLPTL+43+J)
               DFPRE1(J)=STATEV(19*NSLPTL+43+J)
               DEFD1(J)=STATEV(20*NSLPTL+43+J)
               EFFPAT1(J)=STATEV(21*NSLPTL+43+J)
               DDMODG1(J)=STATEV(22*NSLPTL+43+J)
               DDIMDG1(J)=STATEV(23*NSLPTL+43+J)
               D111DG1(J)=STATEV(24*NSLPTL+43+J)
               D100DG1(J)=STATEV(25*NSLPTL+43+J)
               STRENS1(J)=STATEV(26*NSLPTL+43+J)
               DO I=1,3
                  IDNOR=IDNOR+1
                  SPNOR1(I,J)=STATEV(IDNOR)

                  IDDIR=IDDIR+1
                  SPDIR1(I,J)=STATEV(IDDIR)
               END DO
            END DO

            DO J=1,NTENS
               STRES1(J)=STRESS(J)
               DO I=1,NTENS
                  DDSDE1(I,J)=DDSDDE(I,J)
               END DO
            END DO

         END IF

C-----  Increments of stress DSOLD, and solution dependent state
C     variables DGAMOD, DTAUOD, DGSPOD, DSPNRO, DSPDRO (for the next
C     iteration)
C
         DO I=1,NTENS
            DSOLD(I)=DSTRES(I)
         END DO
C---ITERATION
         DO J=1,NSLPTL
            DGAMOD(J)=DGAMMA(J)
            DTAUOD(J)=DTAUSP(J)
            DGSPOD(J)=DGSLIP(J)
            DTAUNSOD(J)=DTAUNS(J)
            DDMODGOD(J)=DDMODG(J)
            DDMOOD(J)=DDMO(J)
            DDIMDGOD(J)=DDIMDG(J)
            DDIMMOD(J)=DDIMM(J)
            DISDOD(J)=DISD(J)
            DDF111DGOD(J)=D111DG(J)
            DDF111OD(J)=DDF111(J)
            DDF100DGOD(J)=D100DG(J)
            DDF100OD(J)=DDF100(J)
            DDFPREDGOD(J)=DPREDG(J)
            DDFPREOD(J)=DDFPRE(J)
            DO I=1,3
               DSPNRO(I,J)=DSPNOR(I,J)
               DSPDRO(I,J)=DSPDIR(I,J)
            END DO
         END DO

C-----  Check if the iteration solution converges
         IDBACK=0
C         ID=0
C         DO I=1,NSET
C            DO J=1,NSLIP(I)
C               ID=ID+1
          DO I=1,NSLPTL
            IF (NOSCHM.EQ.1) THEN
              X=(STATEV(2*NSLPTL+I)-(STATEV(I)-SIGMA0))
     2          /(SIGMA0-STATEV(26*NSLPTL+43+I))
            ELSE
              X=STATEV(2*NSLPTL+I)/STATEV(I)
            END IF
c            IF (X.LE.0.0D0) THEN!(lbt:2025/05/11: 取消X的非负性)
c              X=EPSLIM
c            ELSE 
c              IF (ISNAN(X)) THEN
c                X=1.0D0-EPSLIM
c              END IF
c            END IF
            RESIDU=THETA*DTIME*FITP(X)+DTIME*(1.0D0-
     3      THETA)*FSLIP1(I)-DGAMMA(I)
            IF (DABS(RESIDU).GT.GAMERR) IDBACK=1
          END DO
C-   RESIDU=THETA*DTIME*F(X,PROPS(65+8*I))+DTIME*(1.0D0-THETA)*
C-   2               FSLIP1(ID)-DGAMMA(ID)
C         IF((NOEL.EQ.1).AND.(IDBACK.EQ.0)) THEN 
C             write(*,*) 'KINC  ITRNUM  TIME  DTIME'
C             write(*,*) KINC, NITRTN, TIME(2), DTIME
C         END IF
          
         IF (IDBACK.NE.0.AND.NITRTN.LT.ITRMAX) THEN
C-----  Iteration: arrays for iteration
!            IF (NOSCHM.EQ.1) THEN
              CALL ITERNS (NOEL, NSLPTL, DISDOD(1), DDMODGOD(1), 
     2                     DDIMDGOD(1), DDF111DGOD(1),DDF100DGOD(1), 
     3                     DDFPREDGOD(1),DF111(1), DF100(1), DFPRE(1),
     4                     DHDGDG, IRADON)
!            ELSE
!              CALL ITERATION (STATEV(NSLPTL+1), STATEV(2*NSLPTL+1),
!     2                      STATEV(1), STATEV(9*NSLPTL+1), NSLPTL,
!     3                      NSET, NSLIP, ND, PROPS(97), DGAMOD, DHDGDG)
!            END IF
          

            GO TO 1000

         ELSE IF (NITRTN.GE.ITRMAX) THEN
C-----  Solution not converge within maximum number of iteration (the
C     solution without iteration will be used)
C
            STATEV(NSTATV-14)=TOTDMO1
            STATEV(NSTATV-13)=TOTDIM1
            STATEV(NSTATV-12)=TOTDIS1
            STATEV(NSTATV-11)=TOT1111
            STATEV(NSTATV-10)=TOT1001
            STATEV(NSTATV-9)=TOTDLP1
            STATEV(NSTATV-8)=TOTPRE1
            STATEV(NSTATV-7)=TOTDEF1
            STATEV(NSTATV-6)=TLFDIS1
            
            DO J=1,NSLPTL
               STATEV(14*NSLPTL+43+J)=DMD1(J)
               STATEV(15*NSLPTL+43+J)=DIMD1(J)
               STATEV(16*NSLPTL+43+J)=DISD1(J)
               STATEV(17*NSLPTL+43+J)=DF1111(J)
               STATEV(18*NSLPTL+43+J)=DF1001(J)
               STATEV(19*NSLPTL+43+J)=DFPRE1(J)
               STATEV(20*NSLPTL+43+J)=DEFD1(J)
               STATEV(21*NSLPTL+43+J)=EFFPAT1(J)
               STATEV(22*NSLPTL+43+J)=DDMODG1(J)
               STATEV(23*NSLPTL+43+J)=DDIMDG1(J)
               STATEV(24*NSLPTL+43+J)=D111DG1(J)
               STATEV(25*NSLPTL+43+J)=D100DG1(J)
               STATEV(26*NSLPTL+43+J)=STRENS1(J)
            END DO
            
            DO J=1,NTENS
               STRESS(J)=STRES1(J)
               DO I=1,NTENS
                  DDSDDE(I,J)=DDSDE1(I,J)
               END DO
            END DO

            IDNOR=3*NSLPTL
            IDDIR=6*NSLPTL
            DO J=1,NSLPTL
               STATEV(J)=GSLP1(J)
               STATEV(NSLPTL+J)=GAMMA1(J)
               STATEV(2*NSLPTL+J)=TAUSP1(J)

               DO I=1,3
                  IDNOR=IDNOR+1
                  STATEV(IDNOR)=SPNOR1(I,J)

                  IDDIR=IDDIR+1
                  STATEV(IDDIR)=SPDIR1(I,J)
               END DO
            END DO
         END IF
      END IF

C-----  Total cumulative shear strains on all slip systems (sum of the
C     absolute values of shear strains in all slip systems)
C
      DO I=1,NSLPTL
         STATEV(9*NSLPTL+1)=STATEV(9*NSLPTL+1)+DABS(DGAMMA(I))
      END DO
      
!-----  Update transportation matrix 
      DO I=1,3
         DO J=1,3
            E_DSPIN(I,J)=0.0D0
           ENDDO
        ENDDO

      DO J=1,3
           DO I=1,J
              IF (J.GT.I) THEN
                 IJ2=I+J-2
                 IF (MOD(IJ2,2).EQ.1) THEN
                    TERM1=1.0D0
                 ELSE
                    TERM1=-1.0D0
                 END IF

C--------µ¯ÐÔÐý×ªÕÅÁ¿E_DSPIN=ËÙ¶ÈÌÝ¶ÈLµÄ·´¶Ô³ÆÕÅÁ¿-ËÜÐÔÐý×ªÕÅÁ¿

                 E_DSPIN(I,J)=E_DSPIN(I,J)+TERM1*DSPIN(IJ2)
                 E_DSPIN(J,I)=E_DSPIN(J,I)-TERM1*DSPIN(IJ2)

                DO K=1,NSLPTL
                    E_DSPIN(I,J)=E_DSPIN(I,J)-TERM1*DGAMMA(K)*
     2                           SLPSPN(IJ2,K)
                    E_DSPIN(J,I)=E_DSPIN(J,I)+TERM1*DGAMMA(K)*
     2                           SLPSPN(IJ2,K)
                 END DO
              END IF
           END DO
         END DO
         

   
        DO 50 I=1,3
         DO 50 J=1,3
           IF(I.EQ.J)E_DSPIN(I,J)=1.0D0+E_DSPIN(I,J)
           
50    CONTINUE
        
        CALL MULTIP(E_DSPIN,3,3,RROT,3, RRROT)
        
        DO I=1,3
         DO J=1,3
         RROT(I,J)=RRROT(I,J)
         END DO
        END DO
        
         K=0
         DO I=1,3
          DO J=1,3
            K=K+1
           STATEV(13*NSLPTL+K)=RROT(I,J)
          END DO
         END DO

!-------- Lattice rotation matrix CROT(3,3)         
         CALL MULTIP(RROT,3,3,ROTATE,3,CROT)
         
c         IF(NOEL.EQ.20)WRITE(6,*)KINC, 'RROT',RROT
c         IF(NOEL.EQ.20)WRITE(6,*)KINC, 'ROTATE',ROTATE
c         IF(NOEL.EQ.20)WRITE(6,*)KINC, 'CROT',CROT

!-------New elastic matrix in global systems D(6,6)    
C-------Modified by SJQ, now can choose to update D(6,6) or not.
        IF(DUPDT.EQ.1) THEN
c           CALL ELASTO(DLOCAL,CROT,D)
           !(lbt:2025/07/08: 利用DOLD(6,6)来实现没有孔隙率时的更新)
           CALL ELASTO(DLOCAL,CROT,DOLD)
        END IF
         
        IE_SW=14*NSLPTL
      IE=0
      DO I=1,6
          DO J=1,6
             IE=1+IE
c             STATEV(IE_SW+IE)=DI,J)
             STATEV(IE_SW+IE)=DOLD(I,J)
             !(lbt:2025/07/08: 利用DOLD(6,6)来实现没有孔隙率时的更新)
          END DO
      END DO

         
         DO I=1, 3
          DO J=1, I
           TT=CROT(I,J)
           CROT(I,J)=CROT(J,I)
           CROT(J,I)=TT
          END DO
         END DO 

!------- Euler angles of the element          
         CALL RotMatrixToAngles(CROT,angle1, 3)

C-- Misorientation matrix corresponding to initial orientation: MISROT(3,3)=inverse(CROT)*ROTATE
C--¾§¸ñ³õÊ¼È¡ÏòÎª Ga=inverse(ROTATE), ±äÐÎºóµÄ¾§¸ñÈ¡ÏòÎªGb=inverse CROT 
C--È¡Ïò²î¾ØÕóÎªGab=Gb*inverse 

      CALL MULTIP(CROT,3,3,ROTATE,3, XMISROT)
C---rotaion angle corresponding to the misorientation matrix: STATEV(205) 
      XMIS=XMISROT(1,1)+XMISROT(2,2)+XMISROT(3,3)
C   IF(DABS(XMIS-3.0D0).gt.1.0D-5)THEN 
C     STATEV(205)=ACOS ((XMIS-1.0D0)/2.0D0)*180.0D0/PI
C   ELSE     
C          STATEV(205)=0.0D0
C   END IF
C        AXIS1=XMISROT(2,3)-XMISROT(3,2)
C        AXIS2=XMISROT(3,1)-XMISROT(1,3)
C        AXIS3=XMISROT(1,2)-XMISROT(2,1)
C
C         AXIS=SQRT(AXIS1*AXIS1+AXIS2*AXIS2+AXIS3*AXIS3)
C---rotaion axis corresponding to the  misorientation matrix: STATEV(206)-STATEV(208)
C         IF (AXIS.GT.0.0D0)THEN
C          AXIS1=AXIS1/AXIS
C          AXIS2=AXIS2/AXIS
C          AXIS3=AXIS3/AXIS
C        END IF
C         STATEV(206)=AXIS1
C         STATEV(207)=AXIS2
C         STATEV(208)=AXIS3
C-- rotation angle around XRD[1,0,0]: STATEV(209)
C        CALL ROTANGLE(XRD,XMISROT, XANGLE)        
C        STATEV(209)=XANGLE*180.0D0/PI
C-- rotation angle around XTD[0,0,1]: STATEV(210)
C        CALL ROTANGLE(XTD,XMISROT,XANGLE)
C        STATEV(210)=XANGLE*180.0D0/PI
C-- rotation angle around XND[0,1,0]: STATEV(211)
C       CALL ROTANGLE(XND,XMISROT,XANGLE)    
C       STATEV(211)=XANGLE*180.0D0/PI        
C     E1=TIME(2)-1.0D0
C     e2=TIME(2)-2.0D0
C       e3=TIME(2)-0.1D0
C       e4=TIME(2)-0.2D0
C       IF((MOD(KINC,10).EQ.0) .AND. (NOEL.LE.3552)) THEN
c         WRITE(80,3000)KINC, NOEL,STATEV(206), STATEV(207), STATEV(208)    
C         WRITE(6,*) KINC, NOGRAIN, NOEL,angle1(1),angle1(2),angle1(3)
C 3000    FORMAT(2(3x, i5),3f8.2)
C       END IF
       
      RETURN
      END


C---¼ÆËãÈ¡Ïò²î¾ØÕó MIS(3,3)·Ö½âÎªÆXDÖáÐý×ªµÄÐý×ª½ÇANGLE
      SUBROUTINE ROTANGLE(XD,XMIS,ANGLE00)
        
       IMPLICIT NONE
       real(kind=8)::XD(3), XMIS(3,3)
       REAL*8 ANGLE00, ANGLE01, ANGLE02

        ANGLE01=XD(1)*(XMIS(3,2)-XMIS(2,3))+XD(2)*(XMIS(1,3)-XMIS(3,1))
     2         +XD(3)*(XMIS(2,1)-XMIS(1,2)) 
        ANGLE02=(XD(1)*XD(1)-1.0D0)*XMIS(1,1)+
     2         (XD(2)*XD(2)-1.0D0)*XMIS(2,2)+
     3         (XD(3)*XD(3)-1.0D0)*XMIS(3,3)+
     4          XD(1)*XD(2)*(XMIS(1,2)+XMIS(2,1))+
     5         XD(1)*XD(3)*(XMIS(1,3)+XMIS(3,1))+
     6         XD(2)*XD(3)*(XMIS(2,3)+XMIS(3,2))
        
       IF (ANGLE02.NE.0.0D0)THEN
        ANGLE00=ANGLE01/ANGLE02
          ANGLE00=DATAN(ANGLE00)
       ELSE        
        ANGLE00=0.0D0
       END IF       

c      IF(N.EQ.20)write(6,*)ANGLE01,ANGLE02,ANGLE00

       RETURN
       END

      SUBROUTINE MULTIP(A,N,M,B,L,C)
      IMPLICIT NONE
C-----  MATRIX MULTIPLY
      INTEGER I,J,K,N,M,L
      real(kind=8)::A(N,M),B(M,L),C(N,L)
      
      DO 10 I=1,N
         DO 10 J=1,L
            C(I,J)=0.0D0
            DO 10 K=1,M
               C(I,J)=C(I,J)+A(I,K)*B(K,J)
10    CONTINUE
      RETURN
      END

      SUBROUTINE ELASTO(EMATX0,T,EMATX)
      IMPLICIT NONE

C-----  Calculate the transformed E

      real(kind=8)::T1(6,6),ET(6,6),T1T(6,6),EMATX0(6,6),T(3,3),
     2              EMATX(6,6)
      
      REAL*8 TWO
      DATA TWO /2.0D0/
      REAL*8 T11,T12,T13,T21,T22,T23,T31,T32,T33
      INTEGER I,J

      T11=T(1,1)
      T12=T(1,2)
      T13=T(1,3)
      T21=T(2,1)
      T22=T(2,2)
      T23=T(2,3)
      T31=T(3,1)
      T32=T(3,2)
      T33=T(3,3)
      T1(1,1)=T11*T11
      T1(1,2)=T12*T12
      T1(1,3)=T13*T13
      T1(1,4)=T11*T12
      T1(1,5)=T11*T13
      T1(1,6)=T12*T13
      T1(2,1)=T21*T21
      T1(2,2)=T22*T22
      T1(2,3)=T23*T23
      T1(2,4)=T21*T22
      T1(2,5)=T21*T23
      T1(2,6)=T22*T23
      T1(3,1)=T31*T31
      T1(3,2)=T32*T32
      T1(3,3)=T33*T33
      T1(3,4)=T31*T32
      T1(3,5)=T31*T33
      T1(3,6)=T32*T33
      T1(4,1)=TWO*T11*T21
      T1(4,2)=TWO*T12*T22
      T1(4,3)=TWO*T13*T23
      T1(4,4)=T11*T22+T21*T12
      T1(4,5)=T13*T21+T11*T23
      T1(4,6)=T13*T22+T12*T23
      T1(5,1)=TWO*T11*T31
      T1(5,2)=TWO*T12*T32
      T1(5,3)=TWO*T13*T33
      T1(5,4)=T12*T31+T11*T32
      T1(5,5)=T13*T31+T11*T33
      T1(5,6)=T13*T32+T12*T33
      T1(6,1)=TWO*T21*T31
      T1(6,2)=TWO*T22*T32
      T1(6,3)=TWO*T23*T33
      T1(6,4)=T22*T31+T21*T32
      T1(6,5)=T23*T31+T21*T33
      T1(6,6)=T23*T32+T22*T33
      CALL MULTIP(EMATX0,6,6,T1,6,ET)
      DO 10 I=1,6
         DO 10 J=1,6
            T1T(J,I)=T1(I,J)
10    CONTINUE
      CALL MULTIP(T1T,6,6,ET,6,EMATX)
      RETURN
      END
        
          
      SUBROUTINE RotMatrixToAngles(
     &   crot, angle1, n
     &   )
      
      USE PARBANK
      implicit NONE
      integer n
      real*8  angle1(n)
      real*8  crot(n,n)
      real*8  sth
c
c---------------------------------------------------------------------72
c
c------- compute euler angles from [C] (in radians)
c
      angle1(2) = dacos(crot(3,3))
      if ((dabs(crot(3,3)) .ne. 1.0D0)) then
         angle1(1) = atan(-crot(3,1)/crot(3,2))
         angle1(3) = atan(crot(1,3)/crot(2,3))
C        WRITE(90,*)'MM',crot(1,3), crot(2,3)  
      else 
         angle1(1) = 0.0D0
         angle1(3) = atan(-crot(2,1)/crot(1,1))
      end if
      
      if (angle1(1).LT.0.0D0) then
         angle1(1)=angle1(1)+PI
      end if     
           
      if (crot(3,1)/(dsin(angle1(2))*dsin(angle1(1))).LE. 0.0D0) then
         angle1(1)=angle1(1)+PI
      end if
      
      if (angle1(3).LT.0.0D0) then
         angle1(3)=angle1(3)+PI
      end if   
      
      if (crot(1,3)/(dsin(angle1(2))*dsin(angle1(3))).LE. 0.0D0) then
         angle1(3) = angle1(3) + PI
      end if
      
c      TD3=-cos(angle1(1))*sin(angle1(2))
c      ERR=TD3-crot(3,2)
       angle1(1)=angle1(1)*180.0D0/PI
       angle1(2)=angle1(2)*180.0D0/PI
       angle1(3)=angle1(3)*180.0D0/PI

c      IF (ABS(ERR).GT.0.01D0)angle1(1)=angle1(1)+180.0D0
c      IF(crot(1,3).GT.0.0D0.and.angle1(3).LT.0.0D0)angle1(3)=angle1(3)+180.0D0
c      IF(crot(1,3).LT.0.0D0.and.crot(2,3).LT.0.0D0)angle1(3)=angle1(3)+180.0D0
      return
      END
      
      SUBROUTINE ROTATION (PROP, ROTATE)

C-----  This subroutine calculates the rotation matrix, i.e. the
C     direction cosines of cubic crystal [100], [010] and [001]
C     directions in global system

C-----  The rotation matrix is stored in the array ROTATE.

C-----  Use single precision on cray
C
      USE PARBANK
      IMPLICIT NONE
      REAL(KIND=8)::PROP(16), ROTATE(3,3), TERM1(3,3), TERM2(3,3)
      INTEGER::INDX(3)
      INTEGER  I,J,K
      REAL*8 DCMP, ANGLE1, ANGLE2
    
C-----  Subroutines:
C
C       CROSS  -- cross product of two vectors
C
C       LUDCMP -- LU decomposition
C
C       LUBKSB -- linear equation solver based on LU decomposition
C                 method (must call LUDCMP first)


C-----  PROP -- constants characterizing the crystal orientation
C               (INPUT)
C
C            PROP(1) - PROP(3) -- direction of the first vector in
C                                 local cubic crystal system
C            PROP(4) - PROP(6) -- direction of the first vector in
C                                 global system
C
C            PROP(9) - PROP(11)-- direction of the second vector in
C                                 local cubic crystal system
C            PROP(12)- PROP(14)-- direction of the second vector in
C                                 global system
C
C-----  ROTATE -- rotation matrix (OUTPUT):
C
C            ROTATE(i,1) -- direction cosines of direction [1 0 0] in
C                           local cubic crystal system
C            ROTATE(i,2) -- direction cosines of direction [0 1 0] in
C                           local cubic crystal system
C            ROTATE(i,3) -- direction cosines of direction [0 0 1] in
C                           local cubic crystal system

C-----  local matrix: TERM1
      CALL CROSS (PROP(1), PROP(9), TERM1, ANGLE1)

C-----  LU decomposition of TERM1
      CALL LUDCMP (TERM1, 3, 3, INDX, DCMP)

C-----  inverse matrix of TERM1: TERM2
      DO J=1,3
         DO I=1,3
            IF (I.EQ.J) THEN
               TERM2(I,J)=1.0D0
            ELSE
               TERM2(I,J)=0.0D0
            END IF
         END DO
      END DO

      DO J=1,3
         CALL LUBKSB (TERM1, 3, 3, INDX, TERM2(1,J))
      END DO

C-----  global matrix: TERM1
      CALL CROSS (PROP(4), PROP(12), TERM1, ANGLE2)

c      DO I=1,3
c       TERM1(I,3)=-TERM1(I,3)
c      END DO 

C-----  Check: the angle between first and second vector in local and
C     global systems must be the same.  The relative difference must be
C     less than 0.1%.
C
      IF (DABS(ANGLE1/ANGLE2-1.0D0).GT.0.001D0) THEN
         WRITE (6,*)
     2      '***ERROR - angles between two vectors are not the same'
         STOP
      END IF

C-----  rotation matrix: ROTATE
      DO J=1,3
         DO I=1,3
            ROTATE(I,J)=0.0D0
            DO K=1,3
               ROTATE(I,J)=ROTATE(I,J)+TERM1(I,K)*TERM2(K,J)
            END DO
         END DO
      END DO

      RETURN
      END


      SUBROUTINE CROSS (A, B, C, ANGLE)

C-----  (1) normalize vectors A and B to unit vectors
C       (2) store A, B and A*B (cross product) in C

C-----  Use single precision on cray
C
           IMPLICIT NONE
           REAL(KIND=8)::A(3), B(3), C(3,3)
           REAL*8 SUM1, SUM2, ANGLE, SUM3
           INTEGER I,J

           SUM1=DSQRT(A(1)**2.0D0+A(2)**2.0D0+A(3)**2.0D0)
           SUM2=DSQRT(B(1)**2.0D0+B(2)**2.0D0+B(3)**2.0D0)

           IF (SUM1.EQ.0.0D0) THEN
              WRITE (6,*) '***ERROR - first vector is zero'
              STOP
           ELSE
              DO I=1,3
                 C(I,1)=A(I)/SUM1
              END DO
           END IF

           IF (SUM2.EQ.0.0D0) THEN
              WRITE (6,*) '***ERROR - second vector is zero'
              STOP
           ELSE
              DO I=1,3
                 C(I,2)=B(I)/SUM2
              END DO
           END IF

           ANGLE=0.0D0
           DO I=1,3
              ANGLE=ANGLE+C(I,1)*C(I,2)
           END DO
           ANGLE=DACOS(ANGLE)

           C(1,3)=C(2,1)*C(3,2)-C(3,1)*C(2,2)
           C(2,3)=C(3,1)*C(1,2)-C(1,1)*C(3,2)
           C(3,3)=C(1,1)*C(2,2)-C(2,1)*C(1,2)
           SUM3=DSQRT(C(1,3)**2.0D0+C(2,3)**2.0D0+C(3,3)**2.0D0)
           IF (SUM3.LT.1.0D-8) THEN
              WRITE (6,*)
     2           '***ERROR - first and second vectors are parallel'
               STOP
            END IF

           RETURN
           END


C----------------------------------------------------------------------
C---See D. Cereceda et al. International Journal of Plasticity 78 (2016) 242
C---for more details.

      SUBROUTINE NONSCHMID (NSLPTL, SLPDIR, SLPNOR, SLPDEF2, SLPSPN2)
      
      USE PARBANK
      IMPLICIT NONE
      REAL(KIND=8)::SLPDIR(3,NSLPTL),SLPNOR(3,NSLPTL),SLPDEF2(6,NSLPTL),
     2          SLPSPN2(3,NSLPTL), SCHN1(3,NSLPTL), TATDEF(6,NSLPTL), 
     3          TATSPN(3,NSLPTL), GNDEF(6,NSLPTL), GNSPN(3,NSLPTL),
     4          TERMA2(3,NSLPTL), TERMA3(3,NSLPTL)
      INTEGER I,J, NSLPTL
C---Find N1 for each slip plane. 
C---Note that the orders of data in SLPDIR and SLPNOR cannot be changed.
      DO J=1,NSLPTL
      IF (J.LE.24) THEN
         IF (J.LE.12) THEN
           IF (MOD(J,3).EQ.0) THEN
              SCHN1(1,J)=-SLPNOR(1,J-1)
              SCHN1(2,J)=-SLPNOR(2,J-1)
              SCHN1(3,J)=-SLPNOR(3,J-1)
           END IF
           IF (MOD(J,3).EQ.1) THEN
              SCHN1(1,J)=-SLPNOR(1,J+2)
              SCHN1(2,J)=-SLPNOR(2,J+2)
              SCHN1(3,J)=-SLPNOR(3,J+2)
           END IF
           IF (MOD(J,3).EQ.2) THEN
              SCHN1(1,J)=-SLPNOR(1,J-1)
              SCHN1(2,J)=-SLPNOR(2,J-1)
              SCHN1(3,J)=-SLPNOR(3,J-1)
           END IF
         ELSE
           IF (MOD(J,3).EQ.0) THEN
              SCHN1(1,J)=-SLPNOR(1,J-2)
              SCHN1(2,J)=-SLPNOR(2,J-2)
              SCHN1(3,J)=-SLPNOR(3,J-2)
           END IF
           IF (MOD(J,3).EQ.1) THEN
              SCHN1(1,J)=-SLPNOR(1,J+1)
              SCHN1(2,J)=-SLPNOR(2,J+1)
              SCHN1(3,J)=-SLPNOR(3,J+1)
           END IF
           IF (MOD(J,3).EQ.2) THEN
              SCHN1(1,J)=-SLPNOR(1,J+1)
              SCHN1(2,J)=-SLPNOR(2,J+1)
              SCHN1(3,J)=-SLPNOR(3,J+1)
           END IF
         END IF 
      ELSE
         SCHN1(1,J)=0.0D0
         SCHN1(2,J)=0.0D0
         SCHN1(3,J)=0.0D0
      END IF
      END DO
      
C---Calculate T/AT tensors      
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            TATDEF(1,J)=ANS1*SLPDIR(1,J)*SCHN1(1,J)
            TATDEF(2,J)=ANS1*SLPDIR(2,J)*SCHN1(2,J)
            TATDEF(3,J)=ANS1*SLPDIR(3,J)*SCHN1(3,J)
            TATDEF(4,J)=ANS1*(SLPDIR(1,J)*SCHN1(2,J)+SLPDIR(2,J)
     2                  *SCHN1(1,J))
            TATDEF(5,J)=ANS1*(SLPDIR(1,J)*SCHN1(3,J)+SLPDIR(3,J)
     2                  *SCHN1(1,J))
            TATDEF(6,J)=ANS1*(SLPDIR(2,J)*SCHN1(3,J)+SLPDIR(3,J)
     2                  *SCHN1(2,J))
        ELSE
            TATDEF(1,J)=0.0D0
            TATDEF(2,J)=0.0D0
            TATDEF(3,J)=0.0D0
            TATDEF(4,J)=0.0D0
            TATDEF(5,J)=0.0D0
            TATDEF(6,J)=0.0D0
        END IF
      END DO
      
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            TATSPN(1,J)=ANS1*0.5D0*(SLPDIR(1,J)*SCHN1(2,J)-
     2                       SLPDIR(2,J)*SCHN1(1,J))
            TATSPN(2,J)=ANS1*0.5D0*(SLPDIR(3,J)*SCHN1(1,J)-
     2                       SLPDIR(1,J)*SCHN1(3,J))
            TATSPN(3,J)=ANS1*0.5D0*(SLPDIR(2,J)*SCHN1(3,J)-
     2                       SLPDIR(3,J)*SCHN1(2,J))
        ELSE
            TATSPN(1,J)=0.0D0
            TATSPN(2,J)=0.0D0
            TATSPN(3,J)=0.0D0
        END IF
      END DO
      
C---Calculate non-glide tensors 
C---TERMA2 is n x m
C---TERMA3 is n1 x m
      DO J=1,NSLPTL   
         TERMA2(1,J)=SLPNOR(2,J)*SLPDIR(3,J)-SLPNOR(3,J)*SLPDIR(2,J)
         TERMA2(2,J)=SLPNOR(3,J)*SLPDIR(1,J)-SLPNOR(1,J)*SLPDIR(3,J)
         TERMA2(3,J)=SLPNOR(1,J)*SLPDIR(2,J)-SLPNOR(2,J)*SLPDIR(1,J)
      END DO
      DO J=1,NSLPTL   
         TERMA3(1,J)=SCHN1(2,J)*SLPDIR(3,J)-SCHN1(3,J)*SLPDIR(2,J)
         TERMA3(2,J)=SCHN1(3,J)*SLPDIR(1,J)-SCHN1(1,J)*SLPDIR(3,J)
         TERMA3(3,J)=SCHN1(1,J)*SLPDIR(2,J)-SCHN1(2,J)*SLPDIR(1,J)
      END DO
      
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            GNDEF(1,J)=ANS2*TERMA2(1,J)*SLPNOR(1,J)
            GNDEF(2,J)=ANS2*TERMA2(2,J)*SLPNOR(2,J)
            GNDEF(3,J)=ANS2*TERMA2(3,J)*SLPNOR(3,J)
            GNDEF(4,J)=ANS2*(TERMA2(1,J)*SLPNOR(2,J)+TERMA2(2,J)
     2                  *SLPNOR(1,J))
            GNDEF(5,J)=ANS2*(TERMA2(1,J)*SLPNOR(3,J)+TERMA2(3,J)
     2                  *SLPNOR(1,J))
            GNDEF(6,J)=ANS2*(TERMA2(2,J)*SLPNOR(3,J)+TERMA2(3,J)
     2                  *SLPNOR(2,J))
        ELSE
          GNDEF(1,J)=0.0D0
          GNDEF(2,J)=0.0D0  
          GNDEF(3,J)=0.0D0  
          GNDEF(4,J)=0.0D0  
          GNDEF(5,J)=0.0D0  
          GNDEF(6,J)=0.0D0  
        END IF
      END DO   
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            GNDEF(1,J)=GNDEF(1,J)+ANS3*TERMA3(1,J)*SCHN1(1,J)
            GNDEF(2,J)=GNDEF(2,J)+ANS3*TERMA3(2,J)*SCHN1(2,J)
            GNDEF(3,J)=GNDEF(3,J)+ANS3*TERMA3(3,J)*SCHN1(3,J)
            GNDEF(4,J)=GNDEF(4,J)+ANS3*(TERMA3(1,J)*SCHN1(2,J)+
     2                 TERMA3(2,J)*SCHN1(1,J))
            GNDEF(5,J)=GNDEF(5,J)+ANS3*(TERMA3(1,J)*SCHN1(3,J)+
     2                 TERMA3(3,J)*SCHN1(1,J))
            GNDEF(6,J)=GNDEF(6,J)+ANS3*(TERMA3(2,J)*SCHN1(3,J)+
     2                 TERMA3(3,J)*SCHN1(2,J))
        ELSE
          GNDEF(1,J)=0.0D0
          GNDEF(2,J)=0.0D0  
          GNDEF(3,J)=0.0D0  
          GNDEF(4,J)=0.0D0  
          GNDEF(5,J)=0.0D0  
          GNDEF(6,J)=0.0D0  
        END IF
      END DO
      
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            GNSPN(1,J)=ANS2*0.5D0*(TERMA2(1,J)*SLPNOR(2,J)-
     2                       TERMA2(2,J)*SLPNOR(1,J))
            GNSPN(2,J)=ANS2*0.5D0*(TERMA2(3,J)*SLPNOR(1,J)-
     2                       TERMA2(1,J)*SLPNOR(3,J))
            GNSPN(3,J)=ANS2*0.5D0*(TERMA2(2,J)*SLPNOR(3,J)-
     2                       TERMA2(3,J)*SLPNOR(2,J))
        ELSE
            GNSPN(1,J)=0.0D0
            GNSPN(2,J)=0.0D0  
            GNSPN(3,J)=0.0D0  
        END IF
      END DO
      
      DO J=1,NSLPTL
        IF (J.LE.24) THEN
            GNSPN(1,J)=GNSPN(1,J)+ANS3*0.5D0*(TERMA3(1,J)*SCHN1(2,J)-
     2                       TERMA3(2,J)*SCHN1(1,J))
            GNSPN(2,J)=GNSPN(2,J)+ANS3*0.5D0*(TERMA3(3,J)*SCHN1(1,J)-
     2                       TERMA3(1,J)*SCHN1(3,J))
            GNSPN(3,J)=GNSPN(3,J)+ANS3*0.5D0*(TERMA3(2,J)*SCHN1(3,J)-
     2                       TERMA3(3,J)*SCHN1(2,J))
        ELSE
          GNSPN(1,J)=0.0D0
          GNSPN(2,J)=0.0D0  
          GNSPN(3,J)=0.0D0  
        END IF
      END DO
      
C--- UPDATE SLPDEF AND SLPSPN
        DO J=1,NSLPTL
          IF (J.LE.24) THEN
            SLPDEF2(1,J)=SLPDEF2(1,J)+GNDEF(1,J)+TATDEF(1,J)
            SLPDEF2(2,J)=SLPDEF2(2,J)+GNDEF(2,J)+TATDEF(2,J)
            SLPDEF2(3,J)=SLPDEF2(3,J)+GNDEF(3,J)+TATDEF(3,J)
            SLPDEF2(4,J)=SLPDEF2(4,J)+GNDEF(4,J)+TATDEF(4,J)
            SLPDEF2(5,J)=SLPDEF2(5,J)+GNDEF(5,J)+TATDEF(5,J)
            SLPDEF2(6,J)=SLPDEF2(6,J)+GNDEF(6,J)+TATDEF(6,J) 
          ELSE
            SLPDEF2(1,J)=0.0D0  
            SLPDEF2(2,J)=0.0D0  
            SLPDEF2(3,J)=0.0D0  
            SLPDEF2(4,J)=0.0D0  
            SLPDEF2(5,J)=0.0D0  
            SLPDEF2(6,J)=0.0D0  
          END IF
        END DO
        DO J=1,NSLPTL
          IF (J.LE.24) THEN
            SLPSPN2(1,J)=SLPSPN2(1,J)+TATSPN(1,J)+GNSPN(1,J)
            SLPSPN2(2,J)=SLPSPN2(2,J)+TATSPN(2,J)+GNSPN(2,J)
            SLPSPN2(3,J)=SLPSPN2(3,J)+TATSPN(3,J)+GNSPN(3,J)
          ELSE
            SLPSPN2(1,J)=0.0D0
            SLPSPN2(2,J)=0.0D0
            SLPSPN2(3,J)=0.0D0
          END IF
        END DO
    
      RETURN
      END
      
C----------------------------------------------------------------------
      SUBROUTINE SLIPSYSNS (NSLIP, SLPDIR, SLPNOR, ROTATE, ND)

C-----  This subroutine generates all slip systems mannully.

C-----  Denote s as a slip direction and m as normal to a slip plane. 
C     In a cubic crystal, (s,m), (-s,m) are  considered different.

C-----  Variables:
C     NSLIP  -- number of independent slip systems in this set
C               (OUTPUT)
C     SLPDIR -- unit vectors of all slip directions  (OUTPUT)
C     SLPNOR -- unit normals to all slip planes  (OUTPUT)
C     ROTATE -- rotation matrix (INPUT)
C          ROTATE(i,1) -- direction cosines of [100] in global system
C          ROTATE(i,2) -- direction cosines of [010] in global system
C          ROTATE(i,3) -- direction cosines of [001] in global system
C
      IMPLICIT NONE
      
      INTEGER ND, NSLIP, I, J, K
      REAL(KIND=8)::SLPDIR(3,ND), SLPNOR(3,ND), 
     2              ROTATE(3,3), TERM(3)
      REAL*8 RMOD2,RMOD3,RMOD6
      
      RMOD2=DSQRT(2.0D0)
      RMOD3=DSQRT(3.0D0)
      RMOD6=DSQRT(6.0D0)
      NSLIP=ND

      ! fcc ---> (jlf)
      SLPDIR(1:3,1)=(/1.d0,-1.d0,0.d0/)
      SLPDIR(1:3,2)=(/1.d0,0.d0,-1.d0/)
      SLPDIR(1:3,3)=(/0.d0,1.d0,-1.d0/)
      SLPDIR(1:3,4)=(/1.d0,-1.d0,0.d0/)
      SLPDIR(1:3,5)=(/1.d0,0.d0,1.d0/)
      SLPDIR(1:3,6)=(/0.d0,1.d0,1.d0/)
      SLPDIR(1:3,7)=(/1.d0,0.d0,-1.d0/)
      SLPDIR(1:3,8)=(/1.d0,1.d0,0.d0/)
      SLPDIR(1:3,9)=(/0.d0,1.d0,1.d0/)
      SLPDIR(1:3,10)=(/0.d0,1.d0,-1.d0/)
      SLPDIR(1:3,11)=(/1.d0,1.d0,0.d0/)
      SLPDIR(1:3,12)=(/1.d0,0.d0,1.d0/)

      ! fcc ---> (jlf)
      SLPNOR(1:3,1)=(/1.d0,1.d0,1.d0/)
      SLPNOR(1:3,2)=(/1.d0,1.d0,1.d0/)
      SLPNOR(1:3,3)=(/1.d0,1.d0,1.d0/)
      SLPNOR(1:3,4)=(/1.d0,1.d0,-1.d0/)
      SLPNOR(1:3,5)=(/1.d0,1.d0,-1.d0/)
      SLPNOR(1:3,6)=(/1.d0,1.d0,-1.d0/)
      SLPNOR(1:3,7)=(/1.d0,-1.d0,1.d0/)
      SLPNOR(1:3,8)=(/1.d0,-1.d0,1.d0/)
      SLPNOR(1:3,9)=(/1.d0,-1.d0,1.d0/)
      SLPNOR(1:3,10)=(/-1.d0,1.d0,1.d0/)
      SLPNOR(1:3,11)=(/-1.d0,1.d0,1.d0/)
      SLPNOR(1:3,12)=(/-1.d0,1.d0,1.d0/)

      DO I=1,3
         DO K=1,ND
            SLPDIR(I,K)=SLPDIR(I,K)/RMOD3
            SLPNOR(I,K)=SLPNOR(I,K)/RMOD2
         END DO
      END DO


      IF (NSLIP.EQ.0) THEN
         WRITE (6,*)
     *      'There is no slip direction normal to the slip planes!'
         STOP

      ELSE

C-----  Unit vectors in slip directions: SLPDIR, and unit normals to
C     slip planes: SLPNOR in global system
C
         DO J=1,NSLIP
            DO I=1,3
               TERM(I)=0.0D0
               DO K=1,3
                  TERM(I)=TERM(I)+ROTATE(I,K)*SLPDIR(K,J)
               END DO
            END DO
            DO I=1,3
               SLPDIR(I,J)=TERM(I)
            END DO

            DO I=1,3
               TERM(I)=0.0D0
               DO K=1,3
                  TERM(I)=TERM(I)+ROTATE(I,K)*SLPNOR(K,J)
               END DO
            END DO
            DO I=1,3
               SLPNOR(I,J)=TERM(I)
            END DO  
 !          write(80,*)'J=',J
 !           write(80,*)'SLIPDIR=',SLPDIR(1,J),SLPDIR(2,J),SLPDIR(3,J)
 !           write(80,*)'SLIPNOR=',SLPNOR(1,J),SLPNOR(2,J),SLPNOR(3,J)
         END DO

      END IF

      RETURN
      END


      SUBROUTINE SLIPSYS (ISPDIR, ISPNOR, NSLIP, SLPDIR, SLPNOR,
     2                    ROTATE, ND)

C-----  This subroutine generates all slip systems in the same set for
C     a CUBIC crystal.  For other crystals (e.g., HCP, Tetragonal,
C     Orthotropic, ...), it has to be modified to include the effect of
C     crystal aspect ratio.

C-----  Denote s as a slip direction and m as normal to a slip plane. 
C     In a cubic crystal, (s,-m), (-s,m) and (-s,-m) are NOT considered
C     independent of (s,m).

C-----  Subroutines:  LINE1 and LINE

C-----  Variables:
C
C     ISPDIR -- a typical slip direction in this set of slip systems
C               (integer)  (INPUT)
C     ISPNOR -- a typical normal to slip plane in this set of slip
C               systems (integer)  (INPUT)
C     NSLIP  -- number of independent slip systems in this set
C               (OUTPUT)
C     SLPDIR -- unit vectors of all slip directions  (OUTPUT)
C     SLPNOR -- unit normals to all slip planes  (OUTPUT)
C     ROTATE -- rotation matrix (INPUT)
C          ROTATE(i,1) -- direction cosines of [100] in global system
C          ROTATE(i,2) -- direction cosines of [010] in global system
C          ROTATE(i,3) -- direction cosines of [001] in global system
C
C     NSPDIR -- number of all possible slip directions in this set
C     NSPNOR -- number of all possible slip planes in this set
C     IWKDIR -- all possible slip directions (integer)
C     IWKNOR -- all possible slip planes (integer)


C-----  Use single precision on cray
C
      IMPLICIT NONE
      INTEGER ND
      INTEGER ISPDIR(3), ISPNOR(3), IWKDIR(3,24), IWKNOR(3,24)
      REAL(KIND=8)::SLPDIR(3,ND), SLPNOR(3,ND),ROTATE(3,3),TERM(3)
      INTEGER NSLIP, NSPDIR, NSPNOR, I1, I2, I3, J, I, J1, J2, J3,
     2        IDOT,K
      REAL*8 RMONOR, RMODIR
      NSLIP=0
      NSPDIR=0
      NSPNOR=0

C-----  Generating all possible slip directions in this set
C
C       Denote the slip direction by [lmn].  I1 is the minimum of the
C     absolute value of l, m and n, I3 is the maximum and I2 is the
C     mode, e.g. (1 -3 2), I1=1, I2=2 and I3=3.  I1<=I2<=I3.

      I1=MIN(IABS(ISPDIR(1)),IABS(ISPDIR(2)),IABS(ISPDIR(3)))
      I3=MAX(IABS(ISPDIR(1)),IABS(ISPDIR(2)),IABS(ISPDIR(3)))
      I2=IABS(ISPDIR(1))+IABS(ISPDIR(2))+IABS(ISPDIR(3))-I1-I3

      RMODIR=DSQRT(dble(I1*I1+I2*I2+I3*I3))

C     I1=I2=I3=0
      IF (I3.EQ.0) THEN
         WRITE (6,*) '***ERROR - slip direction is [000]'
         STOP

C     I1=I2=0, I3>0   ---   [001] type
      ELSE IF (I2.EQ.0) THEN
         NSPDIR=3
         DO J=1,3
            DO I=1,3
               IWKDIR(I,J)=0
               IF (I.EQ.J) IWKDIR(I,J)=I3
            END DO
         END DO

C     I1=0, I3>=I2>0
      ELSE IF (I1.EQ.0) THEN

C        I1=0, I3=I2>0   ---   [011] type
         IF (I2.EQ.I3) THEN
            NSPDIR=6
            DO J=1,6
               DO I=1,3
                  IWKDIR(I,J)=I2
                  IF (I.EQ.J.OR.J-I.EQ.3) IWKDIR(I,J)=0
                  IWKDIR(1,6)=-I2
                  IWKDIR(2,4)=-I2
                  IWKDIR(3,5)=-I2
               END DO
            END DO

C        I1=0, I3>I2>0   ---   [012] type
         ELSE
            NSPDIR=12
            CALL LINE1 (I2, I3, IWKDIR(1,1), 1)
            CALL LINE1 (I3, I2, IWKDIR(1,3), 1)
            CALL LINE1 (I2, I3, IWKDIR(1,5), 2)
            CALL LINE1 (I3, I2, IWKDIR(1,7), 2)
            CALL LINE1 (I2, I3, IWKDIR(1,9), 3)
            CALL LINE1 (I3, I2, IWKDIR(1,11), 3)

         END IF

C     I1=I2=I3>0   ---   [111] type
      ELSE IF (I1.EQ.I3) THEN
         NSPDIR=4
         CALL LINE (I1, I1, I1, IWKDIR)

C     I3>I2=I1>0   ---   [112] type
      ELSE IF (I1.EQ.I2) THEN
         NSPDIR=12
         CALL LINE (I1, I1, I3, IWKDIR(1,1))
         CALL LINE (I1, I3, I1, IWKDIR(1,5))
         CALL LINE (I3, I1, I1, IWKDIR(1,9))

C     I3=I2>I1>0   ---   [122] type
      ELSE IF (I2.EQ.I3) THEN
         NSPDIR=12
         CALL LINE (I1, I2, I2, IWKDIR(1,1))
         CALL LINE (I2, I1, I2, IWKDIR(1,5))
         CALL LINE (I2, I2, I1, IWKDIR(1,9))

C     I3>I2>I1>0   ---   [123] type
      ELSE
         NSPDIR=24
         CALL LINE (I1, I2, I3, IWKDIR(1,1))
         CALL LINE (I3, I1, I2, IWKDIR(1,5))
         CALL LINE (I2, I3, I1, IWKDIR(1,9))
         CALL LINE (I1, I3, I2, IWKDIR(1,13))
         CALL LINE (I2, I1, I3, IWKDIR(1,17))
         CALL LINE (I3, I2, I1, IWKDIR(1,21))

      END IF

C-----  Generating all possible slip planes in this set
C
C       Denote the normal to slip plane by (pqr).  J1 is the minimum of
C     the absolute value of p, q and r, J3 is the maximum and J2 is the
C     mode, e.g. (1 -2 1), J1=1, J2=1 and J3=2.  J1<=J2<=J3.

      J1=MIN(IABS(ISPNOR(1)),IABS(ISPNOR(2)),IABS(ISPNOR(3)))
      J3=MAX(IABS(ISPNOR(1)),IABS(ISPNOR(2)),IABS(ISPNOR(3)))
      J2=IABS(ISPNOR(1))+IABS(ISPNOR(2))+IABS(ISPNOR(3))-J1-J3

      RMONOR=DSQRT(dble(J1*J1+J2*J2+J3*J3))

      IF (J3.EQ.0) THEN
         WRITE (6,*) '***ERROR - slip plane is [000]'
         STOP

C     (001) type
      ELSE IF (J2.EQ.0) THEN
         NSPNOR=3
         DO J=1,3
            DO I=1,3
               IWKNOR(I,J)=0
               IF (I.EQ.J) IWKNOR(I,J)=J3
            END DO
         END DO

      ELSE IF (J1.EQ.0) THEN

C     (011) type
         IF (J2.EQ.J3) THEN
            NSPNOR=6
            DO J=1,6
               DO I=1,3
                  IWKNOR(I,J)=J2
                  IF (I.EQ.J.OR.J-I.EQ.3) IWKNOR(I,J)=0
                  IWKNOR(1,6)=-J2
                  IWKNOR(2,4)=-J2
                  IWKNOR(3,5)=-J2
               END DO
            END DO

C     (012) type
         ELSE
            NSPNOR=12
            CALL LINE1 (J2, J3, IWKNOR(1,1), 1)
            CALL LINE1 (J3, J2, IWKNOR(1,3), 1)
            CALL LINE1 (J2, J3, IWKNOR(1,5), 2)
            CALL LINE1 (J3, J2, IWKNOR(1,7), 2)
            CALL LINE1 (J2, J3, IWKNOR(1,9), 3)
            CALL LINE1 (J3, J2, IWKNOR(1,11), 3)

         END IF

C     (111) type
      ELSE IF (J1.EQ.J3) THEN
         NSPNOR=4
         CALL LINE (J1, J1, J1, IWKNOR)

C     (112) type
      ELSE IF (J1.EQ.J2) THEN
         NSPNOR=12
         CALL LINE (J1, J1, J3, IWKNOR(1,1))
         CALL LINE (J1, J3, J1, IWKNOR(1,5))
         CALL LINE (J3, J1, J1, IWKNOR(1,9))

C     (122) type
      ELSE IF (J2.EQ.J3) THEN
         NSPNOR=12
         CALL LINE (J1, J2, J2, IWKNOR(1,1))
         CALL LINE (J2, J1, J2, IWKNOR(1,5))
         CALL LINE (J2, J2, J1, IWKNOR(1,9))

C     (123) type
      ELSE
         NSPNOR=24
         CALL LINE (J1, J2, J3, IWKNOR(1,1))
         CALL LINE (J3, J1, J2, IWKNOR(1,5))
         CALL LINE (J2, J3, J1, IWKNOR(1,9))
         CALL LINE (J1, J3, J2, IWKNOR(1,13))
         CALL LINE (J2, J1, J3, IWKNOR(1,17))
         CALL LINE (J3, J2, J1, IWKNOR(1,21))

      END IF

C-----  Generating all slip systems in this set
C
C-----  Unit vectors in slip directions: SLPDIR, and unit normals to
C     slip planes: SLPNOR in local cubic crystal system
C
C      WRITE (6,*) '          '
c      WRITE (6,*) ' #          Slip plane          Slip direction'

      DO J=1,NSPNOR
         DO I=1,NSPDIR

            IDOT=0
            DO K=1,3
               IDOT=IDOT+IWKDIR(K,I)*IWKNOR(K,J)
            END DO

            IF (IDOT.EQ.0) THEN
               NSLIP=NSLIP+1
               DO K=1,3
                  SLPDIR(K,NSLIP)=IWKDIR(K,I)/RMODIR
                  SLPNOR(K,NSLIP)=IWKNOR(K,J)/RMONOR
               END DO

c               WRITE (6,10) NSLIP,
c     2                      (IWKNOR(K,J),K=1,3), (IWKDIR(K,I),K=1,3)

            END IF

         END DO
      END DO
10    FORMAT(1X,I2,9X,'(',3(1X,I2),1X,')',10X,'[',3(1X,I2),1X,']')

c      WRITE (6,*) 'Number of slip systems in this set = ',NSLIP
c      WRITE (6,*) '          '

      IF (NSLIP.EQ.0) THEN
         WRITE (6,*)
     *      'There is no slip direction normal to the slip planes!'
         STOP

      ELSE

C-----  Unit vectors in slip directions: SLPDIR, and unit normals to
C     slip planes: SLPNOR in global system
C
         DO J=1,NSLIP
            DO I=1,3
               TERM(I)=0.0D0
               DO K=1,3
                  TERM(I)=TERM(I)+ROTATE(I,K)*SLPDIR(K,J)
               END DO
            END DO
            DO I=1,3
               SLPDIR(I,J)=TERM(I)
            END DO

            DO I=1,3
               TERM(I)=0.0D0
               DO K=1,3
                  TERM(I)=TERM(I)+ROTATE(I,K)*SLPNOR(K,J)
               END DO
            END DO
            DO I=1,3
               SLPNOR(I,J)=TERM(I)
            END DO  
 !          write(80,*)'J=',J
 !           write(80,*)'SLIPDIR=',SLPDIR(1,J),SLPDIR(2,J),SLPDIR(3,J)
 !           write(80,*)'SLIPNOR=',SLPNOR(1,J),SLPNOR(2,J),SLPNOR(3,J)
         END DO

      END IF

      RETURN
      END


      SUBROUTINE LINE (I1, I2, I3, IARRAY)

C-----  Generating all possible slip directions <lmn> (or slip planes
C     {lmn}) for a cubic crystal, where l,m,n are not zeros.

C-----  Use single precision on cray
C
           IMPLICIT NONE
           INTEGER J, I1, I2, I3,I
           INTEGER IARRAY(3,4)

           DO J=1,4
              IARRAY(1,J)=I1
              IARRAY(2,J)=I2
              IARRAY(3,J)=I3
           END DO

           DO I=1,3
              DO J=1,4
                 IF (J.EQ.I+1) IARRAY(I,J)=-IARRAY(I,J)
              END DO
           END DO

           RETURN
           END


      SUBROUTINE LINE1 (J1, J2, IARRAY, ID)

C-----  Generating all possible slip directions <0mn> (or slip planes
C     {0mn}) for a cubic crystal, where m,n are not zeros and m does
C     not equal n.

C-----  Use single precision on cray
C
           IMPLICIT NONE
           INTEGER ID,ID1,J1,ID2,J2
           INTEGER IARRAY(3,2)

           IARRAY(ID,1)=0
           IARRAY(ID,2)=0

           ID1=ID+1
           IF (ID1.GT.3) ID1=ID1-3
           IARRAY(ID1,1)=J1
           IARRAY(ID1,2)=J1

           ID2=ID+2
           IF (ID2.GT.3) ID2=ID2-3
           IARRAY(ID2,1)=J2
           IARRAY(ID2,2)=-J2
 
           RETURN
           END





      SUBROUTINE STRAINRATE (NOSCHM, TAUSLP, GSLIP, NSLPTL, FSLIP,
     2                       DFDXSP, DMD, EFFPAT, STRENS,EPSLIM)
     
     

C-----  This subroutine calculates the shear strain-rate in each slip
C     system for a rate-dependent single crystal.  The POWER LAW
C     relation between shear strain-rate and resolved shear stress
C     proposed by Hutchinson, Pan and Rice, is used here.

C-----  The power law exponents are assumed the same for all slip
C     systems in each set, though they could be different from set to
C     set, e.g. <110>{111} and <110>{100}.  The strain-rate coefficient
C     in front of the power law form are also assumed the same for all
C     slip systems in each set.

C-----  Users who want to use their own constitutive relation may
C     change the function subprograms F and its derivative DFDX,
C     where F is the strain hardening law, dGAMMA/dt = F(X),
C     X=TAUSLP/GSLIP.  The parameters characterizing F are passed into
C     F and DFDX through array PROP.

C-----  Function subprograms:
C
C       F    -- User-supplied function subprogram which gives shear
C               strain-rate for each slip system based on current
C               values of resolved shear stress and current strength
C
C       DFDX -- User-supplied function subprogram dF/dX, where x is the
C               ratio of resolved shear stress over current strength

C-----  Variables:
C
C     GAMMA  -- shear strain in each slip system at the start of time
C               step  (INPUT)
C     TAUSLP -- resolved shear stress in each slip system (INPUT)
C     GSLIP  -- current strength (INPUT)
C     NSLIP  -- number of slip systems in this set (INPUT)
C
C     FSLIP  -- current value of F for each slip system (OUTPUT)
C     DFDXSP -- current value of DFDX for each slip system (OUTPUT)
C
C     PROP   -- material constants characterizing the strain hardening
C               law (INPUT)
C
C               For the current power law strain hardening law
C               PROP(1) -- power law hardening exponent
C               PROP(1) = infinity corresponds to a rate-independent
C               material
C               PROP(2) -- coefficient in front of power law hardening


C-----  Use single precision on cray
C
      USE PARBANK
      IMPLICIT NONE
      REAL(KIND=8), EXTERNAL::FITP, FITPDX
      INTEGER NOSCHM, I, NSLPTL
      REAL*8 X, EPSLIM
      REAL(KIND=8)::TAUSLP(NSLPTL), GSLIP(NSLPTL),
     2          FSLIP(NSLPTL), DFDXSP(NSLPTL), DMD(NSLPTL),
     3          EFFPAT(NSLPTL), STRENS(NSLPTL)
      
      REAL*8 TEMPY
      
      DO I=1,NSLPTL
          IF(NOSCHM.EQ.1) THEN
             X=(TAUSLP(I)-(GSLIP(I)-SIGMA0))/(SIGMA0-STRENS(I))
          ELSE
             X=TAUSLP(I)/GSLIP(I)
          END IF
c          IF (TAUSLP(I).LE.0.0D0) THEN
c            TEMPY=0.0D0
c          ELSE
            TEMPY=X!(2025/05/11:lbt:取消X的非负性)
c          END IF
          
           
C      print 419, TEMPY
C 419   format(2x, f12.10) 
C           IF (TEMPY.GE.1.0D0) THEN
C             TEMPY=1.0D0-EPSLIM
C           END IF
           IF (ISNAN(TEMPY)) THEN
           FSLIP(I)=FITP(1.0D0-EPSLIM)
           DFDXSP(I)=FITPDX(1.0D0-EPSLIM)
           ELSE
               IF (TEMPY.EQ.0.0D0) THEN
               FSLIP(I)=FITP(0.0D0)
               DFDXSP(I)=FITPDX(0.0D0)
               ELSE
               FSLIP(I)=FITP(TEMPY)
               DFDXSP(I)=FITPDX(TEMPY)
               END IF
           END IF 
C      print 457, DMD(I), TEMPY, FSLIP(I), DFDXSP(I)
C 457   format(2x, f12.10, 2x, f12.10, 2x, f12.10, 2x, f12.10) 
      END DO

      RETURN
      END

C-----  Interplotation function
      REAL*8 FUNCTION FITP(TEMPY)
           USE PARBANK
           IMPLICIT NONE
           REAL*8 TEMPY
           FITP=Voh*(ABS(TEMPY))**qEXP*DSIGN(1.D0,TEMPY)!(2025/05/11 lbt)

           RETURN
           END
           
C-----  Interplotation function
      REAL*8 FUNCTION FITPDX(TEMPY)
           USE PARBANK
           IMPLICIT NONE
           REAL*8 TEMPY
           FITPDX=Voh*qEXP*(ABS(TEMPY))**(qEXP-1.0D0)!(2025/05/11 lbt)

           RETURN
           END




C----------------------------------------------------------------------
      SUBROUTINE ITERNS (NOEL, NSLPTL, DISDOD, DDMODGOD, DDIMDGOD, 
     2  DDF111DGOD, DDF100DGOD, DDFPREDGOD, DF111, DF100, DFPRE,
     3  DHDGDG, IRADON)
C-----THE OUTPUT OF THIS SUBROUTINE IS DHDGDG
C-----DHDGDG=(pH/pG)*DGAMMA
        USE PARBANK
        IMPLICIT NONE
        INTEGER I,J, NSLPTL, NOEL, IRADON
        REAL(KIND=8)::DDMODGOD(NSLPTL), DDIMDGOD(NSLPTL), 
     2            DDF111DGOD(NSLPTL), DDF100DGOD(NSLPTL), 
     3            DDFPREDGOD(NSLPTL), DHDGDG(NSLPTL,NSLPTL), 
     4            HRHOL(NSLPTL), DISDOD(NSLPTL), DF111(NSLPTL), 
     5            DF100(NSLPTL), DFPRE(NSLPTL)
        REAL*8 TEMPNS2
        
C-----CALCULATE THE LOWER HARDENING COEF HRHOL
      IF (IRADON.EQ.1) THEN
          
        DO I=1,NSLPTL
        HRHOL(I)=0.0D0
        DO J=1,NSLPTL
        HRHOL(I)=HRHOL(I)+HARDM(I,J)*DISDOD(J)
        END DO
        HRHOL(I)=DSQRT(DABS(HRHOL(I)))
        END DO
        
        DO I=1,NSLPTL
        DO J=1,NSLPTL
          TEMPNS2=0.0D0
          TEMPNS2=TEMPNS2+0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)/
     2            (DDMODGOD(J))!+DDIMDGOD(J))
C         void/loop terms removed (H111=H100=0, contribute zero)

          IF (ISNAN(TEMPNS2)) THEN
            DHDGDG(I,J)=HGGBKUP(NOEL,I,J)
C             write(*,*) 'HGGBKUP IS NAN!'
          ELSE 
            DHDGDG(I,J)=TEMPNS2
          END IF 
          END DO
        END DO 
        
        DO I=1,NSLPTL
          DO J=1,NSLPTL
             HGGBKUP(NOEL,I,J)=DHDGDG(I,J)
          END DO
        END DO    
        
      ELSE 
          
        DO I=1,NSLPTL
        HRHOL(I)=0.0D0
        DO J=1,NSLPTL
        HRHOL(I)=HRHOL(I)+HARDM(I,J)*DISDOD(J)
        END DO
        HRHOL(I)=DSQRT(DABS(HRHOL(I)))
        END DO
        
        DO I=1,NSLPTL
        DO J=1,NSLPTL 
          TEMPNS2=0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)/
     2            (DDMODGOD(J))!+DDIMDGOD(J))
          IF (ISNAN(TEMPNS2)) THEN
            DHDGDG(I,J)=HGGBKUP(NOEL,I,J)
C             write(*,*) 'HGGBKUP IS NAN!'
          ELSE 
            DHDGDG(I,J)=TEMPNS2
          END IF 
          END DO
        END DO 
        
         DO I=1,NSLPTL
            DO J=1,NSLPTL
               HGGBKUP(NOEL,I,J)=DHDGDG(I,J)
            END DO
         END DO
         
      END IF
      
      RETURN 
      END 

      SUBROUTINE LUDCMP (A, N, NP, INDX, D)

C-----  LU decomposition
c-----  A, output
C-----  Use single precision on cray
C
      USE PARBANK
      IMPLICIT NONE
      INTEGER NMAX, I, J, K, N, NP, IMAX
      PARAMETER (NMAX=200)
      REAL*8 TINY
      PARAMETER (TINY=1.0D-20)
      REAL*8 AAMAX, D, SUM, DUM
      REAL(KIND=8)::A(NP,NP), VV(NMAX)
      INTEGER::INDX(N)
      D=1.0D0
      DO I=1,N
         AAMAX=0.0D0

         DO J=1,N
            IF (DABS(A(I,J)).GT.AAMAX) AAMAX=DABS(A(I,J))
         END DO

         IF (AAMAX.EQ.0.0D0) STOP 'ERROR: Singular matrix.'
         VV(I)=1.0D0/AAMAX
      END DO

      DO J=1,N
         DO I=1,J-1
            SUM=A(I,J)

            DO K=1,I-1
               SUM=SUM-A(I,K)*A(K,J)
            END DO

            A(I,J)=SUM
         END DO
         AAMAX=0.0D0

         DO I=J,N
            SUM=A(I,J)

            DO K=1,J-1
               SUM=SUM-A(I,K)*A(K,J)
            END DO

            A(I,J)=SUM
            DUM=VV(I)*DABS(SUM)
            IF (DUM.GE.AAMAX) THEN
               IMAX=I
               AAMAX=DUM
            END IF
         END DO

         IF (J.NE.IMAX) THEN
            DO K=1,N
               DUM=A(IMAX,K)
               A(IMAX,K)=A(J,K)
               A(J,K)=DUM
            END DO

            D=-D
            VV(IMAX)=VV(J)
         END IF

         INDX(J)=IMAX
         IF (A(J,J).EQ.0.0D0) A(J,J)=TINY
         IF (J.NE.N) THEN
            DUM=1.0D0/A(J,J)
            DO I=J+1,N
               A(I,J)=A(I,J)*DUM
            END DO
         END IF

      END DO
      RETURN
      END

      SUBROUTINE LUBKSB (A, N, NP, INDX, B)

C-----  Linear equation solver based on LU decomposition
C-----  A, input; B, output
C-----  Use single precision on cray
C
      IMPLICIT NONE
      INTEGER II, I, LL, J, N, NP
      REAL*8 SUM
      REAL(KIND=8)::A(NP,NP),B(N)
      INTEGER::INDX(N)

      II=0
      DO I=1,N
         LL=INDX(I)
         SUM=B(LL)
         B(LL)=B(I)

         IF (II.NE.0) THEN
            DO J=II,I-1
               SUM=SUM-A(I,J)*B(J)
            END DO
         ELSE IF (SUM.NE.0.0D0) THEN
            II=I
         END IF

         B(I)=SUM
      END DO

      DO I=N,1,-1
         SUM=B(I)

         IF (I.LT.N) THEN
            DO J=I+1,N
               SUM=SUM-A(I,J)*B(J)
            END DO
         END IF

         B(I)=SUM/A(I,I)
      END DO

      RETURN
      END

     
      INCLUDE 'DISEVO3.for'
      include 'uexternaldb.for'
      INCLUDE 'POROSITY.for'