C---  uexternaldb.for - Reads grain Euler angles from external data file
C---  Replaces the old void/loop data reader.
C---  File format: grain_euler.dat
C---    Line 1: NGRAINS MODE  (MODE=0: read from file, MODE=1: random)
C---    Lines 2+: phi1 Phi phi2 (Euler angles in degrees, if MODE=0)

      subroutine uexternaldb(lop,lrstart,time,dtime,kstep,kinc)
      USE PARBANK
      implicit none
      integer lop,lrstart,kstep,kinc
      real(8) time(2),dtime
      REAL*8 FGRAIN
      COMMON/GRAINDATA/FGRAIN(3,100000)
      integer i, ngrains, mode, status, lenoutdir
      character(len=256) site
      REAL R1, R2, R3

      if (lop == 0) then
        call getoutdir(site, lenoutdir)
        site = trim(site)//'/'

        open(unit=1010, file=trim(site)//'grain_euler.dat',
     &       status='OLD', iostat=status)
        if (status /= 0) then
          write(*,*) 'ERROR: grain_euler.dat not found in: ',
     &               trim(site)
          stop
        end if

        read(1010,*) ngrains, mode

        if (mode == 0) then
C         Read explicit Euler angles from file
          do i = 1, ngrains
            read(1010,*, iostat=status) FGRAIN(1,i),
     &                                  FGRAIN(2,i),
     &                                  FGRAIN(3,i)
            if (status /= 0) then
              write(*,*) 'ERROR reading grain ', i
              stop
            end if
          end do
        else
C         Generate random Euler angles
          call RANDOM_SEED()
          do i = 1, ngrains
            call RANDOM_NUMBER(R1)
            call RANDOM_NUMBER(R2)
            call RANDOM_NUMBER(R3)
            FGRAIN(1,i) = R1 * 360.0
            FGRAIN(2,i) = R2 * 180.0
            FGRAIN(3,i) = R3 * 360.0
          end do
        end if

        close(1010)
        write(*,*) 'Grain orientations loaded: ngrains=', ngrains,
     &             ' mode=', mode
      end if

      end
