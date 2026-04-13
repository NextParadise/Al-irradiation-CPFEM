      LOGICAL :: RANDOM_GENERATED = .FALSE.
      REAL :: R1, R2, R3
            

      ! 在UMAT中
      IF (.NOT. RANDOM_GENERATED) THEN
      CALL RANDOM_SEED()
      DO I = 1, 52048
            CALL RANDOM_NUMBER(R1)
            CALL RANDOM_NUMBER(R2)
            CALL RANDOM_NUMBER(R3)
            FGRAIN(1, I) = R1 * 360.0
            FGRAIN(2, I) = R2 * 180.0
            FGRAIN(3, I) = R3 * 360.0
      ENDDO
      RANDOM_GENERATED = .TRUE.
      END IF

      ! 继续使用FGRAIN数组

