C---------------------------------------(C) 2018, SJTU----------------------------------------------
C---STATEMENT: NEITHER THE AUTHORS NOR SJTU GUARANTEES THE TECHNICAL CORRECTNESS OF THIS SUBROUTINE.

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
          DF111(I)=DF111_0 !In this model Prop(4)=total/24 and Prop(5)=total
          DF100(I)=DF100_0
          DFPRE(I)=PROP(6)
          DEFD(I)=DF111(I)+DF100(I)+DFPRE(I)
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
        DO I=1,ND             !+B111*DSQRT(DABS(DF111(I)*S111(I)))
          TEMP1=BRHO*DSQRT(FDD(I))+B100*
     2 DSQRT(DABS(DF100(I)*S100(I)*H100))*coeff+BPRE*
     3 DSQRT(DABS(DFPRE(I)*SPRE(I)*HPRE))
          EFFPAT(I)=1.0D0/TEMP1
        END DO  
        DO I=1,ND
          TOTDMO=TOTDMO+DMD(I)
          TOTDIM=TOTDIM+DIMD(I)
          TOTDIS=TOTDIS+DISD(I)
          TOT111=TOT111+DF111(I)
          TOT100=TOT100+DF100(I)
          TOTDLP=TOTDLP+DF111(I)!+DF100(I) !NOTE THAT 100 IS NOW VOID!!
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
C        write(114514,*) 'FDD(I)=',FDD(I)
C--- Calculate mean free path of dislocations of each slip system.    
        DO I=1,ND
          TEMP1=BRHO*DSQRT(FDD(I))
          EFFPAT(I)=1.0D0/TEMP1
C          write(114514,*) 'EFFPAT(I)=',EFFPAT(I)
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
C       BKSSUM=0.0D0
      IF (IRADON.EQ.1) THEN  
C-----CALCULATE HRHOU and FKHSUM
        DO I=1,ND
	      HRHOU(I)=0.0D0
		      DO J=1,ND
		      HRHOU(I)=HRHOU(I)+HARDM(I,J)*DISD(J)
		      END DO
		    HRHOU(I)=DSQRT(DABS(HRHOU(I)))
          
        FKHSUM=FKHSUM+DF111(I)
C           BKSSUM=BKSSUM+DF100(I)
        END DO
	  
C-----initial value of current strength (OUTPUT)	  
	  DO I=1,ND
          TEMPFKH=0.0087D0*(S111(I)/BURGER+8.1547D0)
          !(2025/4/21 lbt: BURGER instead of BURGER)
          IF (TEMPFKH.LE.0.0D0) THEN 
            TEMPFKH=0.0D0
          END IF
          
C          write(*,*) 'FKSUM, TEMPFK = ', FKHSUM, TEMPFKH
          if (S100(I) <= 2.6d-3) then
            TEMPBKS=0.057d0*(S100(I)/BURGER - 1.403d0)
            !(2025/4/21 lbt: BURGER instead of BURGER)
          ELSE
            TEMPBKS=0.022*(S100(I)/BURGER + 11.55d0)
            !(2025/4/21 lbt: BURGER instead of BURGER)
          end if 
C           TEMPBKS=1.0D0/DSQRT(DF100(I)*S100(I))
          
C           OTHC(I)=(HPRE**SPM*DABS(DFPRE(I)*SPRE(I))**SPM+(H100/TEMPBKS*
C      2 (DLOG(S100(I)*TEMPBKS/BURGER/(S100(I)+TEMPBKS)))**1.5D0*
C      3 (DLOG(TEMPBKS/BURGER))**(-0.5D0))**SPM)

          OTHC(I) = HPRE**SPM*DABS(DFPRE(I)*SPRE(I))**SPM +
     &       (H100*TEMPBKS*DF100(I)**0.667D0*S100(I))**SPM 
          
C          write(*,*) 'OTHC, I = ', OTHC(I), I
          
		GSLIP0(I)=SIGMA0+GMOD*BURGER*((HRHO*HRHOU(I))**2.d0+(H111**SPM*
     2 DABS(TEMPFKH*FKHSUM**0.667D0*S111(I))**SPM+HPRE**SPM*
     3 DABS(DFPRE(I)*SPRE(I))**SPM+
     & (H100*TEMPBKS*DF100(I)**0.667D0*S100(I))**SPM)**(2.0D0/SPM))
     &   **(0.5D0)
C   (2025/4/21 lbt: SIGMA0 instead of SIGMA0)
C   (2025/4/21 lbt: BURGER instead of BURGER)
          
          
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
C      write(114517,'(A5,A10,A10,A10,A10,A10)') 'N','GSLIP0','GMOD','BURGER','HRHO','HRHOU'
	    DO I=1,ND
		    GSLIP0(I)=SIGMA0+GMOD*BURGER*(HRHO*HRHOU(I))
        !(2025/4/21 lbt: SIGMA0 instead of SIGMA0)
        !(2025/4/21 lbt: BURGER instead of BURGER)
C       WRITE(114517,'(I5,E10.3,E10.3,E10.3,E10.3,E10.3)') I,GSLIP0(I),GMOD,BURGER,HRHO,HRHOU(I)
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
C-----CALCULATE THE LOWER HARDENING COEF HRHOL AND FKHSUM
      FKHSUM=0.0D0
      DO I=1,ND
	      HRHOL(I)=0.0D0
		    DO J=1,ND
		      HRHOL(I)=HRHOL(I)+HARDM(I,J)*DISD(J)
		    END DO
		    HRHOL(I)=DSQRT(DABS(HRHOL(I))) !(注意这里是正数)
        FKHSUM=FKHSUM+DF111(I)
      END DO
	  
C-----CALCULATE THE HARDENING MOD H	  
	    DO I=1,ND
	      DO J=1,ND

		    !IF (I.EQ.J) THEN
          TEMP2=0.0D0
          IF (IRADON.EQ.1) THEN
            TEMPFKH=0.0087D0*(S111(I)/BURGER+8.1547D0)
            !(2025/4/21 lbt: BURGER instead of BURGER)
            IF (TEMPFKH.LE.0.0D0) THEN
              TEMPFKH=0.0D0
            END IF
            IF (TEMPFKH.LE.0.0D0) THEN
              TEMPFKH=0.0D0
            END IF
          END IF
C         write(*,*) 'FKSUM, TEMPFK = ', FKHSUM, TEMPFKH

C        TEMP2=TEMP2+1.0D0/SPM*GMOD*BURGER*(DABS(FKHSUM)*DABS(H111*
C      2 TEMPFKH*S111(I))**SPM+OTHC(I))**(1.0D0/SPM-1.0D0)*
C      3 DABS(S111(I)*H111*TEMPFKH)**SPM*D111DG(J)
          IF (IRADON.EQ.1) THEN
            P_ = (DABS(FKHSUM)*DABS(H111*TEMPFKH*S111(I))**SPM+OTHC(I))**
     &      (4.d0/3.d0) + HRHO**2.d0*HRHOL(I)**2.d0 

C           TEMP2=TEMP2+0.5d0*P_**(-0.5d0)*GMOD*BURGER*(
            TEMP2=0.5d0*P_**(-0.5d0)*GMOD*BURGER*(
     &      HRHO**2.d0*HARDM(I,J)*DDMODG(J) + 4.0D0/3.0D0*(DABS(FKHSUM)*DABS(H111*
     &      TEMPFKH*S111(I))**SPM+OTHC(I))**(1.0D0/3.0D0)*
     &      DABS(S111(I)*H111*TEMPFKH)**SPM*D111DG(J)      )
C           (2025/04/21 lbt: BURGER instead of BURGER)
C           (2025/07/03 lbt: The TEMP2 is not a sum)
          ELSE
            TEMP2=0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)*DDMODG(J)  
          END IF
C              TEMP2=TEMP2+0.5D0*GMOD*BURGER*H100/(DSQRT(DABS(DF100(I)
C     2            *S100(I))))*S100(I)*D100DG(I)
            
C              TEMP2=TEMP2+0.5D0*GMOD*BURGER*HPRE/(DSQRT(DABS(DFPRE(I)
C     2            *SPRE(I))))*SPRE(I)*DPREDG(I) 

C               TEMP2=TEMP2+0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)
C      2           *(DDMODG(J))!+DDIMDG(J))!IM/M
              
          IF (ISNAN(TEMP2)) THEN
            H(I,J)=HBCKUP(NOEL,I,J)
            write(*,*) 'HBCKUP IS NAN!'
          ELSE 
            H(I,J)=TEMP2
          END IF 

    !          ELSE
    !            TEMP3=0.5D0*GMOD*BURGER*HRHO/HRHOL(I)*HARDM(I,J)*
    ! 2            (DDMODG(J))!+DDIMDG(J))!IM/M
    !          IF (ISNAN(TEMP3)) THEN
    !              H(I,J)=HBCKUP(NOEL,I,J)
    !          ELSE 
    !              H(I,J)=TEMP3
    !          END IF 
    !        
		  !END IF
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
C-----EVOLUTION OF DEFECT, note that that precipitation is not annihilated by dislocations 
           IF (IRADON.EQ.1) THEN
             TEMP4=-(2.0D0*R111(I)*EFFPAT(I)+3.1415926D0*R111(I)*
     2           R111(I))*DMD(I)*DF111(I)*S111(I)/BURGER
              !(2025/4/21 lbt: BURGER instead of BURGER)
	       IF (ISNAN(TEMP4)) THEN
                 D111DG(I)=D111DG(I)
             ELSE
                 D111DG(I)=TEMP4
             END IF
             DDF111(I)=D111DG(I)*DGAMMA(I)
            
             TEMP5=-(2.0D0*R100(I)*EFFPAT(I)+3.1415926D0*R100(I)*
     2           R100(I))*DMD(I)*DF100(I)*S100(I)/BURGER
             !(2025/4/21 lbt: BURGER instead of BURGER)
           
	       IF (ISNAN(TEMP5)) THEN
                 D100DG(I)=D100DG(I)
             ELSE
                 D100DG(I)=TEMP5
             END IF
             DDF100(I)=0.0D0!D100DG(I)*DGAMMA(I)
           
             DDFPRE(I)=0.0D0
C-----PRECIPITATIONS CANNOT BE VANISHED BY DISLOCATIONS IN THIS MODEL
      !      TEMP6=-(2*RPRE(I)*EFFPAT(I)+3.1415926*RPRE(I)*RPRE(I))*
      !2          DMD(I)*DFPRE(I)*SPRE(I)/BURGER
      !       
	    ! IF (ISNAN(TEMP6)) THEN
      !          DPREDG(I)=DPREDG(I)
      !      ELSE
      !          DPREDG(I)=TEMP6
      !      END IF
      !      DDFPRE(I)=DPREDG(I)*DGAMMA(I)
      !     
           END IF
C-----EVOLUTION OF DISLOCATION     	 
           TEMP7=PMULF*PMUL/BURGER/EFFPAT(I)-2.0D0*RCAP/
     2     BURGER*DMD(I)-PDYN*DMD(I)!-1.0D0*RMIM/BURGER/EFFPAT(I)
            !(2025/4/21 lbt: BURGER instead of BURGER)
C           write(114514,*),'TEMP7=',TEMP7, "EFFPAT(I)=",EFFPAT(I),
C     2       "PMULF=",PMULF,"RCAP=",RCAP
C         (2025/7/3 lbt: RCAP is not used in this model, so it is 0.0D0)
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
C           DDMO(I)=DDMODG(I)*DABS(DGAMMA(I)) !(2025/4/28 lbt: add DABS)
          DDMODG(I)=DDMODG(I)*DSIGN(1.0D0,DGAMMA(I))
          DDMO(I)=DDMODG(I)*DGAMMA(I) !(2025/06/13 lbt: instead of using DABS, adding sign to DDMODG)
           
           TEMP8=0.0D0!1.0D0*RMIM/BURGER/EFFPAT(I)-PDYN*DIMD(I)
           IF (ISNAN(TEMP8)) THEN
              DDIMDG(I)=DDIMDG(I)
           ELSE
              DDIMDG(I)=TEMP8
           END IF
           DDIMM(I)=0.0D0!DDIMDG(I)*DGAMMA(I)
C           TEMP7=PMULF*PMUL/BURGER/EFFPAT(I)-PDYN*DISD(I)
C	     IF (ISNAN(TEMP7)) THEN
C              DDMODG(I)=DDMODG(I)
C           ELSE
C              DDMODG(I)=TEMP7
C           END IF
C           DDMO(I)=DDMODG(I)*DGAMMA(I)
      END DO
      
C-----UPDATE DISLOCATION AND DEFECT DENSITY, AVOID NEGATIVE DENSITY
      DO I=1,ND
          
          IF((DMD(I)+DDMO(I)-DDMOOD(I)).LT.0.0D0) THEN
              DMD(I)=DMD(I)
          ELSE
              IF ((DMD(I)+DDMO(I)-DDMOOD(I)).GT.1.0D20) THEN !(2025/4/29 lbt:1.024D3 to 1.0D20)
                   DMD(I)=DMD(I)
              ELSE
                  DMD(I)=DMD(I)+DDMO(I)-DDMOOD(I)
              END IF
          END IF
          
          

          IF((DIMD(I)+DDIMM(I)-DDIMMOD(I)).LT.0.0D0) THEN
              DIMD(I)=DIMD(I)
          ELSE
              IF ((DIMD(I)+DDIMM(I)-DDIMMOD(I)).GT.1.0D20) THEN !(2025/4/29 lbt:1.024D3 to 1.0D20)
              ELSE
                DIMD(I)=DIMD(I)+DDIMM(I)-DDIMMOD(I)
              END IF
          END IF
          
          DISD(I)=DMD(I)!+DIMD(I)
          
          IF (IRADON.EQ.1) THEN
          
            IF((DF111(I)+DDF111(I)-DDF111OD(I)).LT.0.0D0) THEN
                DF111(I)=DF111(I)
            ELSE
                DF111(I)=DF111(I)+DDF111(I)-DDF111OD(I)
            END IF
          
            IF((DF100(I)+DDF100(I)-DDF100OD(I)).LT.0.0D0) THEN
                DF100(I)=DF100(I)
            ELSE
                DF100(I)=DF100(I)+DDF100(I)-DDF100OD(I)
            END IF
          
            IF((DFPRE(I)+DDFPRE(I)-DDFPREOD(I)).LT.0.0D0) THEN
                DFPRE(I)=DFPRE(I)
            ELSE
                DFPRE(I)=DFPRE(I)+DDFPRE(I)-DDFPREOD(I)
            END IF
          
            DEFD(I)=DF111(I)+DF100(I)+DFPRE(I)
          
          END IF
C          WRITE(114514,*) "DMD(I)=",DMD(I),"DDMO(I)=",DDMO(I),"DDMOOD(I)=",DDMOOD(I)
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
      IF (IRADON.EQ.1) THEN !+B111*DSQRT(DABS(DF111(I)*S111(I)))
        DO I=1,ND
          TEMP9=BRHO*DSQRT(FDD(I))+
     &      B100*DSQRT(DABS(DF100(I)*S100(I)*H100))*coeff
     2      +BPRE*DSQRT(DABS(DFPRE(I)*SPRE(I)*HPRE))
          EFFPAT(I)=1.0D0/TEMP9
        END DO
      ELSE
        DO I=1,ND
          TEMP9=BRHO*DSQRT(FDD(I))
          EFFPAT(I)=1.0D0/TEMP9
        END DO
      END IF
      
C-----SET THE UPPER LIMIT FOR ALL DENSITIES
C-----MANULLY MODIFY HERE
C       DO I=1,ND
C          IF(DMD(I).GT.1.0D6) DMD(I)=1.0D6
c          IF(DIMD(I).GT.1.0D6) DIMD(I)=1.0D6
c          IF(DISD(I).GT.1.0D6) DISD(I)=1.0D6
c          IF(DF111(I).GT.1.0D6) DF111(I)=1.0D6
c          IF(DF100(I).GT.1.0D6) DF100(I)=1.0D6
c          IF(DFPRE(I).GT.1.0D6) DFPRE(I)=1.0D6
c          IF(DEFD(I).GT.1.0D6) DEFD(I)=1.0D6
c       END DO
      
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
          TOT111=TOT111+DF111(I)
          TOT100=TOT100+DF100(I)
          TOTDLP=TOTDLP+DF111(I)!+DF100(I)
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
