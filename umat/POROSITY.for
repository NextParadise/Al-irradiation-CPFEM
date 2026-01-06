C=========================================================================
C 孔隙率计算文件，主要包含下列子程序：
C POROSLPINT               功能为计算有效孔隙率并据此对于滑移系强度进行修正
C POROHARD                 功能为计算有效孔隙率并据此对于硬化刚度矩阵进行修正
C CALC_DPORDG              功能为计算孔隙率对滑移的导数 
C CALC_DPLMDG              功能为计算平均体积塑性应变对滑移导数
C CALC_WEAK_FUNCTION       功能为计算软化函数
C CALC_EFFECTIVE_POROSITY  功能为计算有效孔隙率
C=========================================================================


C-POROSLPINT 功能为计算有效孔隙率并据此对于滑移系强度进行修正
      SUBROUTINE POROSLPINT(GSLIP0, ND, POROS0, PORO_A)
        IMPLICIT NONE
        INTEGER I,ND
        REAL(KIND=8)::GSLIP0(ND), POROS0, W, PORO_A
        CALL CALC_WEAK_FUNCTION(W, POROS0, PORO_A)
        DO I=1,ND
            GSLIP0(I) = GSLIP0(I) * W
        END DO
      RETURN  
      END SUBROUTINE POROSLPINT



C-POROHARD 功能为计算有效孔隙率并据此对于硬化刚度矩阵进行修正
      SUBROUTINE POROHARD(H, ND, POROS, EQVSTR, HYSTR, EQVPL, TAUSLP, 
     2              GSLIP, N, EVALEPN, SEVLEPN, INCLUSF, PORO_A, 
     3              PORO_B, DPORDG)
c 2025/06/06 lbt: 修改了孔隙率对刚度矩阵的影响，增加了B参数
        IMPLICIT NONE
        INTEGER I, J, ND
        REAL(KIND=8)::H(ND, ND), POROS, DPORDG(ND)
        REAL(KIND=8)::HYSTR, EQVSTR, EQVPL, TAUSLP(ND), GSLIP(ND)
        real(KIND=8)::PI=3.1415926535D0
        real(KIND=8)::W, N, PORO_A, PORO_B, L
        real(KIND=8)::EVALEPN !(形核时基体材料的平均等效塑性应变)
        real(KIND=8)::SEVLEPN !(形核时基体材料的等效塑性应变分布的标准差)
        real(KIND=8)::INCLUSF !(形核时夹杂物的体积分数)
        
        CALL CALC_WEAK_FUNCTION(W, POROS, PORO_A)
        CALL CALC_DPORDG(DPORDG(1), ND, POROS, EQVSTR, HYSTR, EQVPL,
     2        TAUSLP(1), EVALEPN, SEVLEPN, INCLUSF, PORO_B, N)
        DO I =1,ND
            DO J=1,ND
c                WRITE(6,*) 'H(I,J) before porosity=', I, J, H(I,J)
                L = GSLIP(I)/W * PORO_A * 
     2          DCOSH(PORO_A * POROS) ** (-2.0D0) * DPORDG(J)
                H(I,J) = H(I,J) * W - L
c                WRITE(6,*) 'L(I,J)=', I, J, L                
c                WRITE(6,*) 'H(I,J) after porosity=', I, J, H(I,J)
            END DO
        END DO
      RETURN  
      END SUBROUTINE POROHARD



C-CALC_DPORDG 功能为计算孔隙率对滑移的导数       
      SUBROUTINE CALC_DPORDG(DFDG, ND, POROS, EQVSTR, HYSTR,
     2              EQVPL, TAUSLP, EVALEPN, SEVLEPN, INCLUSF, PORO_B, N)
        IMPLICIT NONE
        INTEGER I, J, ND
        REAL(KIND=8)::DFDG(ND), POROS
        REAL(KIND=8)::PORO_B, N !(2025/09/23 lbt: PORO_B,待拟合模型参数, N,应变率敏感因子)
        REAL(KIND=8)::X, Y !(滑移应力与等效塑性应变的比值)
        REAL(KIND=8)::DFDGN !(孔隙率形核部分对等效塑性应变的导数)
        REAL(KIND=8)::DFDGE !(孔隙率生长部分对等效塑性应变的导数)
        REAL(KIND=8)::HYSTR, EQVSTR, EQVPL, TAUSLP(ND)
        real(KIND=8)::EVALEPN !(形核时基体材料的平均等效塑性应变)
        real(KIND=8)::SEVLEPN !(形核时基体材料的等效塑性应变分布的标准差)
        real(KIND=8)::INCLUSF !(形核时夹杂物的体积分数)
        real(KIND=8)::PI = 3.1415926535D0               

        DO I = 1, ND
            X = TAUSLP(I)/EQVSTR
            Y = HYSTR/EQVSTR
            IF (X.GE.-1.0D3.AND.X.LE.1.0D3) THEN !(2025/05/26 lbt:如果X为NaN，则将其置为0)
                X = X
            ELSE
                X = 0.0D0
            END IF
            IF (Y.GE.-1.0D3.AND.Y.LE.1.0D3) THEN !(2025/05/26 lbt:如果Y为NaN，则将其置为0)
                Y = Y
            ELSE
                Y = 0.0D0
            END IF
            DFDGN = INCLUSF/(DSQRT(2.0D0*PI)*SEVLEPN) *
     &      DEXP(-0.5D0*((EQVPL-EVALEPN)/SEVLEPN)**2.0D0) * X   
            
            DFDGE = (PORO_B * DSINH((N-0.5D0)/(N+0.5D0)*Y) * 
     &      ((1.0D0-POROS)**(-N)-(1.0D0-POROS))) * DSIGN(1.0D0, X)
            
            DFDG(I) = DFDGN + DFDGE
        END DO
      RETURN  
      END SUBROUTINE CALC_DPORDG

C-POROEVOL 功能为对孔隙率与等效塑性应变进行迭代        
      SUBROUTINE POROEVOL(DGAMMA, ND, POROS, EQVPL, EQVSTR, TAUSLP,
     2                DPORDG)
        IMPLICIT NONE
        INTEGER I, J, ND
        REAL(KIND=8)::DGAMMA(ND), DPOROS, POROS, EQVPL, DPORDG(ND)
        REAL(KIND=8)::EQVSTR, DEQVPL, TAUSLP(ND)
        REAL(KIND=8)::W, X
        DPOROS = 0.0D0
        DEQVPL = 0.0D0
        DO I = 1, ND
            X = TAUSLP(I)/EQVSTR
            IF (X.GE.-1.0D3.AND.X.LE.1.0D3) THEN !(2025/05/26 lbt:如果X为NaN，则将其置为0)
                X = X
            ELSE
                X = 0.0D0
            END IF    
            DPOROS = DPOROS + DGAMMA(I) * DPORDG(I)
            DEQVPL = DEQVPL + DGAMMA(I) * X
        END DO
        EQVPL = EQVPL + DEQVPL
        POROS = POROS + DPOROS

      RETURN
      END SUBROUTINE POROEVOL



C-CALC_WEAK_FUNCTION 功能为计算软化函数
      SUBROUTINE CALC_WEAK_FUNCTION(W, POROS, PORO_A)
        IMPLICIT NONE
        REAL(KIND=8)::POROS, W, PORO_A
        W = (1-DTANH(PORO_A*POROS))
      RETURN  
      END SUBROUTINE CALC_WEAK_FUNCTION




