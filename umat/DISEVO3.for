C---------------------------------------(C) 2018, SJTU----------------------------------------------
C---STATEMENT: NEITHER THE AUTHORS NOR SJTU GUARANTEES THE TECHNICAL CORRECTNESS OF THIS SUBROUTINE.
C---Modified 2026: Removed void/dislocation loop (DF111/DF100) code. Precipitate-only version.

      SUBROUTINE DISREAD (NOEL, ND, DMD, DIMD, DISD, DF111, DF100,
     2  DFPRE, DEFD, EFFPAT, TOTDMO, TOTDIM, TOTDIS, TOT111, TOT100,
     3  TOTDLP, TOTPRE, TOTDEF, PROP, SLPDIR, SLPNOR, IRADON)
C---  This sub is used to read input files of dislocation and defect density
C     Currently, we assume that each slip system has the same density.
      USE PARBANK
      IMPLICIT NONE
      INTEGER I,J,K,ND,NOEL, IRADON
      REAL*8 TEMP1, TOTDMO, TOTDIM, TOTDIS, TOT111,TOT100,TOTDLP,TOTPRE,
     2       TOTDEF
      real(kind=8)::DISD(ND), DMD(ND), DIMD(ND), DEFD(ND), DF111(ND),
     2          DF100(ND), DFPRE(ND), EFFPAT(ND), PROP(6), SLPDIR(3,ND),
     3          SLPNOR(3,ND), FDD(ND)
C--- MANNULLY MODIFY HERE!
      IF (IRADON.EQ.1) THEN
        DO I=1,ND
          DMD(I)=PROP(1)
          DIMD(I)=PROP(2)+PROP(3)
          DISD(I)=DMD(I)+DIMD(I)
          DF111(I)=0.0D0
          DF100(I)=0.0D0
          DFPRE(I)=PROP(6)
          DEFD(I)=DFPRE(I)
        END DO
c--- Calculate forrest dislocation density of each slip system.
        DO I=1,ND
         FDD(I)=0.0D0
         DO K=1,ND
            FDD(I)=FDD(I)+DISD(K)*dABS(SLPNOR(1,I)*SLPDIR(1,K)+
     2            SLPNOR(2,I)*SLPDIR(2,K)+SLPNOR(3,I)*SLPDIR(3,K))
         END DO
        END DO
C--- Calculate mean free path of dislocations of each slip system.
        DO I=1,ND
          TEMP1=BRHO*DSQRT(FDD(I))+BPRE*
     2      DSQRT(DABS(DFPRE(I)*SPRE(I)*HPRE))
          EFFPAT(I)=1.0D0/TEMP1
        END DO
        DO I=1,ND
          TOTDMO=TOTDMO+DMD(I)
          TOTDIM=TOTDIM+DIMD(I)
          TOTDIS=TOTDIS+DISD(I)
          TOT111=0.0D0
          TOT100=0.0D0
          TOTDLP=0.0D0
          TOTPRE=TOTPRE+DFPRE(I)
          TOTDEF=TOTDEF+DEFD(I)
        END DO
      ELSE
        DO I=1,ND
          DMD(I)=PROP(1)
          DIMD(I)=PROP(2)+PROP(3)
          DISD(I)=DMD(I)+DIMD(I)
          DF111(I)=0.0D0
          DF100(I)=0.0D0
          DFPRE(I)=0.0D0
          DEFD(I)=0.0D0
        END DO
c--- Calculate forrest dislocation density of each slip system.
        DO I=1,ND
          FDD(I)=0.0D0
          DO K=1,ND
            FDD(I)=FDD(I)+DISD(K)*dABS(SLPNOR(1,I)*SLPDIR(1,K)+
     2            SLPNOR(2,I)*SLPDIR(2,K)+SLPNOR(3,I)*SLPDIR(3,K))
          END DO
        END DO
C--- Calculate mean free path of dislocations of each slip system.
        DO I=1,ND
          TEMP1=BRHO*DSQRT(FDD(I))
          EFFPAT(I)=1.0D0/TEMP1
        END DO

        DO I=1,ND
          TOTDMO=TOTDMO+DMD(I)
          TOTDIM=TOTDIM+DIMD(I)
          TOTDIS=TOTDIS+DISD(I)
          TOT111=0.0D0
          TOT100=0.0D0
          TOTDLP=0.0D0
          TOTPRE=0.0D0
          TOTDEF=0.0D0
        END DO
      END IF

      RETURN
      END


      SUBROUTINE DISGSLPINIT (GSLIP0, ND, DISD, DF111,
     2  DF100, DFPRE, IRADON, OTHC)
C-----  This subroutine calculates the initial value of the slip system
C       based on initial dislocation and defect density.
C
      USE PARBANK
      IMPLICIT NONE
      INTEGER I,J,K,IRADON,ND
      REAL(KIND=8)::GSLIP0(ND), HRHOU(ND),DISD(ND), DF111(ND),
     2     DF100(ND), DFPRE(ND), OTHC(ND)
      REAL*8 TEMPBKS, TEMPFKH, FKHSUM

      FKHSUM=0.0D0
      IF (IRADON.EQ.1) THEN
C-----CALCULATE HRHOU
        DO I=1,ND
	      HRHOU(I)=0.0D0
		      DO J=1,ND
		      HRHOU(I)=HRHOU(I)+HARDM(I,J)*DISD(J)
		      END DO
		    HRHOU(I)=DSQRT(DABS(HRHOU(I)))
        END DO

C-----initial value of current strength (OUTPUT) - precipitate only
	  DO I=1,ND
          OTHC(I) = HPRE**SPM*DABS(DFPRE(I)*SPRE(I))**SPM

		GSLIP0(I)=SIGMA0+GMOD*BURGER*((HRHO*HRHOU(I))**2.d0+
     &   (HPRE**SPM*DABS(DFPRE(I)*SPRE(I))**SPM)**(2.0D0/SPM))
     &   **(0.5D0)

        END DO
      ELSE
C-----CALCULATE HRHOU
        DO I=1,ND
	      HRHOU(I)=0.0D0
		      DO J=1,ND
		      HRHOU(I)=HRHOU(I)+HARDM(I,J)*DISD(J)
		      END DO
		    HRHOU(I)=DSQRT(DABS(HRHOU(I)))
        END DO

C-----initial value of current strength (OUTPUT)
	    DO I=1,ND
		    GSLIP0(I)=SIGMA0+GMOD*BURGER*(HRHO*HRHOU(I))
      END DO
      END IF
      RETURN
      END


      SUBROUTINE DISHARD (H, NOEL, ND, DISD, DF111, D111DG, DF100,
     2  D100DG, DFPRE, DPREDG, DDMODG, DDIMDG, IRADON, OTHC)
C-----THIS SUBROUTINE IS USED TO CALCULATE HARDENING MATRIX H BASED ON DISLOCATION

      USE PARBANK
      IMPLICIT NONE
      INTEGER ND,I,J,IRADON,NOEL
      REAL*8 TEMP2, TEMP3, TEMPFKH, FKHSUM
      REAL(KIND=8)::HRHOL(ND), H(ND,ND), DISD(ND), DF111(ND),
     2   D111DG(ND), DF100(ND),D100DG(ND), DFPRE(ND), DPREDG(ND),
     3   DDMODG(ND), DDIMDG(ND), OTHC(ND), P_
C-----CALCULATE THE LOWER HARDENING COEF HRHOL
      FKHSUM=0.0D0
      DO I=1,ND
	      HRHOL(I)=0.0D0
		    DO J=1,ND
		      HRHOL(I)=HRHOL(I)+HARDM(I,J)*DISD(J)
		    END DO
		    HRHOL(I)=DSQRT(DABS(HRHOL(I)))
      END DO

C-----CALCULATE THE HARDENING MOD H
	    DO I=1,ND
	      DO J=1,ND

          TEMP2=0.0D0
          IF (IRADON.EQ.1) THEN
            P_ = OTHC(I)**(4.d0/3.d0) + HRHO**2.d0*HRHOL(I)**2.d0

            TEMP2=0.5d0*P_**(-0.5d0)*GMOD*BURGER*(
     &      HRHO**2.d0*HARDM(I,J)*DDMODG(J))
          ELSE
            TEMP2=0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)*DDMODG(J)
          END IF

          IF (ISNAN(TEMP2)) THEN
            H(I,J)=HBCKUP(NOEL,I,J)
            write(*,*) 'HBCKUP IS NAN!'
          ELSE
            H(I,J)=TEMP2
          END IF

		    END DO
      END DO
C-----BACKUP A COPY OF H MATRIX IF NAN HAPPENS
      DO I=1,ND
	      DO J=1,ND
          HBCKUP(NOEL,I,J)=H(I,J)
        END DO
      END DO

      RETURN
      END


      SUBROUTINE EVOLUTION (ND,DF111,DMD,D111DG,DDF111,DGAMMA,DF100,
     2  D100DG,DDF100,DFPRE,DPREDG,DDFPRE,EFFPAT,DDMODG,
     3  DDMO,DIMD,DDIMDG,DDIMM,DISD,DEFD,TOTDMO,TOTDIM,TOTDIS,
     4  TOT111,TOT100,TOTDLP,TOTPRE,TOTDEF, SLPDIR, SLPNOR, IRADON,
     5  DDMOOD, DDIMMOD,DDF111OD,DDF100OD,DDFPREOD)
      USE PARBANK
      IMPLICIT NONE
      INTEGER ND, I,IRADON, K
      REAL*8 TEMP4, TEMP5, TEMP6, TEMP7, TEMP8, TEMP9, TOTDMO, TOTDIM,
     2       TOTDIS, TOT111,TOT100,TOTDLP,TOTPRE,TOTDEF

      REAL(KIND=8)::DF111(ND),DMD(ND),D111DG(ND),DDF111(ND),DGAMMA(ND),
     2  DF100(ND),D100DG(ND),DDF100(ND),DFPRE(ND),DPREDG(ND),DDFPRE(ND),
     3  EFFPAT(ND),DDMODG(ND),DDMO(ND),DIMD(ND),DDIMDG(ND),DDIMM(ND),
     4  DISD(ND),DEFD(ND), SLPDIR(3,ND), SLPNOR(3,ND), FDD(ND),
     5  DDMOOD(ND), DDIMMOD(ND), DDF111OD(ND),DDF100OD(ND),DDFPREOD(ND)
      DO I=1,ND
C-----EVOLUTION OF DEFECT - void/loop removed, precipitates don't evolve
           IF (IRADON.EQ.1) THEN
             D111DG(I)=0.0D0
             DDF111(I)=0.0D0
             D100DG(I)=0.0D0
             DDF100(I)=0.0D0
             DDFPRE(I)=0.0D0
C-----PRECIPITATIONS CANNOT BE VANISHED BY DISLOCATIONS IN THIS MODEL
           END IF
C-----EVOLUTION OF DISLOCATION
           TEMP7=PMULF*PMUL/BURGER/EFFPAT(I)-2.0D0*RCAP/
     2     BURGER*DMD(I)-PDYN*DMD(I)
           IF (ISNAN(TEMP7)) THEN
              DDMODG(I)=DDMODG(I)
           ELSE
              DDMODG(I)=TEMP7
           END IF
	     IF (ISNAN(TEMP7)) THEN
              DDMODG(I)=DDMODG(I)
           ELSE
              DDMODG(I)=TEMP7
           END IF
          DDMODG(I)=DDMODG(I)*DSIGN(1.0D0,DGAMMA(I))
          DDMO(I)=DDMODG(I)*DGAMMA(I)

           TEMP8=0.0D0
           IF (ISNAN(TEMP8)) THEN
              DDIMDG(I)=DDIMDG(I)
           ELSE
              DDIMDG(I)=TEMP8
           END IF
           DDIMM(I)=0.0D0
      END DO

C-----UPDATE DISLOCATION AND DEFECT DENSITY, AVOID NEGATIVE DENSITY
      DO I=1,ND

          IF((DMD(I)+DDMO(I)-DDMOOD(I)).LT.0.0D0) THEN
              DMD(I)=DMD(I)
          ELSE
              IF ((DMD(I)+DDMO(I)-DDMOOD(I)).GT.1.0D20) THEN
                   DMD(I)=DMD(I)
              ELSE
                  DMD(I)=DMD(I)+DDMO(I)-DDMOOD(I)
              END IF
          END IF


          IF((DIMD(I)+DDIMM(I)-DDIMMOD(I)).LT.0.0D0) THEN
              DIMD(I)=DIMD(I)
          ELSE
              IF ((DIMD(I)+DDIMM(I)-DDIMMOD(I)).GT.1.0D20) THEN
              ELSE
                DIMD(I)=DIMD(I)+DDIMM(I)-DDIMMOD(I)
              END IF
          END IF

          DISD(I)=DMD(I)

          IF (IRADON.EQ.1) THEN

            DF111(I)=0.0D0
            DF100(I)=0.0D0

            IF((DFPRE(I)+DDFPRE(I)-DDFPREOD(I)).LT.0.0D0) THEN
                DFPRE(I)=DFPRE(I)
            ELSE
                DFPRE(I)=DFPRE(I)+DDFPRE(I)-DDFPREOD(I)
            END IF

            DEFD(I)=DFPRE(I)

          END IF
      END DO


c--- Calculate forrest dislocation density of each slip system.
      DO I=1,ND
         FDD(I)=0.0D0
         DO K=1,ND
            FDD(I)=FDD(I)+DISD(K)*dABS(SLPNOR(1,I)*SLPDIR(1,K)+
     2            SLPNOR(2,I)*SLPDIR(2,K)+SLPNOR(3,I)*SLPDIR(3,K))
         END DO
      END DO
C-----UPDATE EFFECTIVE MEAN FREE PATH
      IF (IRADON.EQ.1) THEN
        DO I=1,ND
          TEMP9=BRHO*DSQRT(FDD(I))+
     2      BPRE*DSQRT(DABS(DFPRE(I)*SPRE(I)*HPRE))
          EFFPAT(I)=1.0D0/TEMP9
        END DO
      ELSE
        DO I=1,ND
          TEMP9=BRHO*DSQRT(FDD(I))
          EFFPAT(I)=1.0D0/TEMP9
        END DO
      END IF

C-----UPDATE TOTAL DISLOCATION AND DEFECT DENSITY
      TOTDMO=0.0D0
      TOTDIM=0.0D0
      TOTDIS=0.0D0

      TOT111=0.0D0
      TOT100=0.0D0
      TOTDLP=0.0D0
      TOTPRE=0.0D0
      TOTDEF=0.0D0

      IF (IRADON.EQ.1) THEN
        DO I=1,ND
          TOTDMO=TOTDMO+DMD(I)
          TOTDIM=TOTDIM+DIMD(I)
          TOTDIS=TOTDIS+DISD(I)
          TOTPRE=TOTPRE+DFPRE(I)
          TOTDEF=TOTDEF+DEFD(I)
        END DO
      ELSE
        DO I=1,ND
          TOTDMO=TOTDMO+DMD(I)
          TOTDIM=TOTDIM+DIMD(I)
          TOTDIS=TOTDIS+DISD(I)
        END DO
      END IF

      RETURN
      END
