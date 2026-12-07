


      subroutine argparse()
      implicit none
      
C     Command line argument reading variables
      integer i,n_args
      character*256 arg
      character*256 prog_name

C     Static variable to track if we have already parsed args
      logical ldiagset
      save ldiagset
      data ldiagset /.false./

C     diag_com.f -- idiag, iquiet, iprint
      include "../common_blocks/diag_com.f"

C     ******************************************************



C     *******************************************************
C     ****************   CODE *******************************
C     *******************************************************

      if (.not. ldiagset) then
C           Set idiag to 1 for standard print statements. Set to zero to suppress
            idiag=0
C           Set iquiet to 1 to reduce writing to intermdiate meta files (such as .drv)
            iquiet=0
C           Set iprint to 1 to output kk.out and test.out (LBL) files
            iprint=1

C           Read command line arguments
            call getarg(0,prog_name)
            n_args = iargc()
            i = 1
            do while (i .le. n_args)
                  call getarg(i, arg)
                  select case (trim(arg))
                        case ('-d', '--diagnostics')
                              idiag = 1
                        
                        case ('-q', '--quiet')
                              iquiet = 1
                        
                        case ('-n', '--no-print')
                              iprint = 0
                        
                        case ('-h', '--help')
                              write(*,'(A)') "Usage: " // trim(prog_name) // " [-d] [-h] [-n] [-q]"
                              write(*,*) ""
                              write(*,*) "    -d --diagnostics"
                              write(*,*) "        Sets `idiag` to 1, prints out diagnostic messages at runtime"
                              write(*,*) ""
                              write(*,*) "    -h --help"
                              write(*,*) "        Prints this help message"
                              write(*,*) ""
                              write(*,*) "    -n --no-print"
                              write(*,*) "        Sets `iprint` to 0, does not output 'kk.out' (jacobian) and 'test.out' (LBL) files"
                              write(*,*) ""
                              write(*,*) "    -q --quiet"
                              write(*,*) "        Sets `iquiet` to 1, reduces writing to intermediate meta files (e.g. <runname>.drv)"
                              stop
                        case default
                              write(*,*) "Unknown option: ", trim(arg)
                  end select
                  i = i+1
            end do
C           Set flag that tells us if we have already read the arguments or not
            ldiagset = .true.
      endif
      
      return
      end