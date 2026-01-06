      subroutine uexternaldb(lop,lrstart,time,dtime,kstep,kinc)
      USE PARBANK
      implicit none
      integer:: lop,lrstart,kstep,kinc
      real(8):: time(2),dtime
      integer:: lenoutdir,i,j
      character (len=120) site
      character (len=120) str
      real(8):: dpa_val,dpa_read
      integer:: status

      if (lop == 0) then  ! call at the start of the analysis

C         ! read dpa value from the screen
C         write(*,*) 'Please input dpa value:'
C         read(*,*) dpa_read
          
      !---------file path----------
        call getoutdir( site, lenoutdir )
        site=trim(site)//'/' 

        open(unit=1006,file=trim(site)//'DvNv_inp.dat')
        open(unit=1007,file=trim(site)//'dpa_inp.dat')
        read(1007,*) dpa_read
        read(1006,'(a256)') str ! header
        do i=1,999
            read(1006,*,iostat=status) 
     &          dpa_val, S100_0, DF100_0, S111_0, DF111_0, DF100_0_all
            if (status /= 0) then
                write(*,*) 'dpa value is not found!'
                stop
            else
                if (dpa_val == dpa_read) exit
            end if
        end do
        write(*,*) 'dpa D_void(nm) N_void(x10^22 m^-3)
     &  D_loop(nm) N_loop(x10^22 m^-3)'
        write(*,'(5(f12.5,2x))') 
     &   dpa_val, S100_0, DF100_0, S111_0, DF111_0, DF100_0_all

        ! 空洞密度10^24数量级时乘1/3
        if (dpa_val >= 0.d0 .and. dpa_val <= 0.01+1.d-5) then
          coeff = 0.d0
        else if (dpa_val > 0.01+1.d-5 .and. dpa_val <= 0.1+1.d-5) then
          coeff = 1.d0/3.d0
        else if (dpa_val > 0.1+1.d-5) then
          coeff = 1.d0
        end if
        coeff = 1.d0
C         coeff = sqrt(DF100_0/DF100_0_all)
C         coeff = 0.58
        
        S111_0 = S111_0*1.d-3
        S100_0 = S100_0*1.d-3
        DF111_0 = DF111_0*1.d4/24.d0
        DF100_0 = DF100_0*1.d4

      end if      
      end