      subroutine wavesetc(runname,vkstart,vkend,vkstep,nconv,vconv,
     1 fwhm,ishape,nwave,vwave)
C     $Id:
C     ******************************************************************
C     Subroutine to calculate which 'calculation' wavelengths are needed
C     to cover the required 'convolution wavelengths'.
C
C     Input variables
C	runname	character*100 Run-name
C	vkstart	real	start wavenumber of k-tables
C	vkend	real	end wavenumber of k-tables
C	vkstep  real	wavenumber step of ktables
C	nconv 	integer	Number of convolution wavelengths
C	vconv(mconv) real	Convolution wavenumbers
C	fwhm	real	FWHM of convolved spectrum
C
C     Output variables
C	nwave	integer Number of calculation wavenumbers
C	vwave(mwave) real Calculation wavenumbers
C 
C
C     Pat Irwin	19/5/97		Original
C     Pat Irwin 21/3/00		Converted from NIMS
C     Pat Irwin 17/10/03	Tidied for Nemesis
C
C     ******************************************************************
      implicit none
      include '../radtran/includes/arrdef.f'
      include 'arraylen.f'

      integer, intent(in) :: nconv
      integer, intent(out) :: nwave
      real, intent(in) :: fwhm,vkstart,vkend,vkstep

      real :: v1,v2,temp,vcentral
      real :: xdiff,test,dv,vj
      integer :: i,j,k,ico,nco,j1,j2,nconv1,nsub,jj
      integer :: ishape,savemax,status
      parameter (savemax = 1000000)

      real, intent(in) :: vconv(mconv)
      real, intent(out) :: vwave(mwave)
      real, allocatable :: fil(:),vfil(:),save(:)
 
c      real :: save(savemax),vfil(maxfil),fil(maxfil)

      logical flag
      integer ramnorm,ramiray,ramspace,ramio,ramj,ramn
      integer ramidx,ramlastidx,ramntarg
      real ramlam,ramlast,ramtarget,ramcoord
      logical ramexist,ramneed
      character*100 ramfile
      character*100 runname,runname1
      integer idiag,iquiet
      common/diagnostic/idiag,iquiet
C     *******************************************************************

C     If k-tables are tabulated on an irregular wavelength grid OR have
C     have been calculated with a built-in instrument function then
C     just set the calculation wavelengths to be the convolution wavelengths




      if(nconv.lt.1.or.nconv.gt.mconv.or.
     1   nconv.gt.savemax)then
       print*,'wavesetc: Invalid NCONV',nconv
       stop 1
      endif

      allocate (save(savemax),STAT=status)
      if(status.gt.0)then
       print*,'error in wavesetc.f'
       print*,'save was not properly allocated'
       stop
      endif

      do i=1,savemax
       save(i)=0.0
      enddo

      ico = 0
      if(fwhm.lt.0.0)then

        allocate (vfil(maxfil),fil(maxfil),STAT=status)
        if(status.gt.0)then
         print*,'error in wavesetc.f'
         print*,'vfil and fil were not properly allocated'
         stop
        endif


        call file(runname,runname1,'fil')
        if(idiag.gt.0)print*,'Reading : ',runname1
        open(12,file=runname1,status='old')
         read(12,*)nconv1
         if(nconv.ne.nconv1)then
          print*,'Error in wavesetc'
          print*,'Number of channels in filter file not the same as'
          print*,'number of channels is spectral measurement file'
          print*,'nconv1,nconv : ',nconv1,nconv
          stop
         endif
         do 442 k=1,nconv1
          read(12,*)vcentral
          read(12,*)nsub
          if(nsub.gt.1000)then
           print*,'Error in wavesetc: vfil array not big enough'
           print*,nsub
           stop
          endif
          do j=1,nsub
           read(12,*)vfil(j),fil(j)
          enddo

          do 443 i=1,nconv
           dv = abs(vcentral-vconv(i))

           if(dv.lt.0.00001)then
            j1=int((vfil(1)-vkstart)/vkstep)-1
            j2=int((vfil(nsub)-vkstart)/vkstep)+1
            v1 = vkstart + (j1-1)*vkstep
            v2 = vkstart + (j2-1)*vkstep
            if(v1.lt.vkstart.or.v2.gt.vkend)then
              if(idiag.gt.0)then
               print*,'Warning from wavesetc'
               print*,'Channel wavelengths not covered by ktables'
               print*,'v1,v2,vkstart,vkend',v1,v2,vkstart,vkend
              endif
            endif

            do jj=j1,j2
             if(ico.ge.savemax)then
              print*,'wavesetc: SAVE overflow'
              stop 1
             endif
             ico=ico+1
             vj = vkstart + jj*vkstep
             save(ico)=vj
            enddo

           endif

443       continue

442      continue

        close(12)

        deallocate(vfil,fil)

      else

        do 444 i=1,nconv
          if(ishape.eq.0)then
           dv = 0.5*fwhm
          elseif(ishape.eq.1)then
           dv = fwhm
          elseif(ishape.eq.2)then
           dv = 3*0.5*fwhm/sqrt(alog(2.0))
          else
           dv = 3*fwhm
          endif

          j1=int((vconv(i)-dv-vkstart)/vkstep)
          j2=2+int((vconv(i)+dv-vkstart)/vkstep)
          v1 = vkstart + (j1-1)*vkstep
          v2 = vkstart + (j2-1)*vkstep
          if(v1.lt.vkstart.or.v2.gt.vkend)then
              if(idiag.gt.0)then
               print*,'Warning from wavesetc'
               print*,'Channel wavelengths not covered by ktables'
               print*,'v1,v2,vkstart,vkend',v1,v2,vkstart,vkend
              endif
          endif

          do j=j1,j2
           v2 = v1 + (j-j1)*vkstep
           if(v2.ge.vkstart.and.v2.le.vkend)then
            if(ico.ge.savemax)then
             print*,'wavesetc: SAVE overflow'
             stop 1
            endif
            ico = ico+1
            save(ico)=v2
           endif
          end do

444     continue

      endif

C     Raman requires source wavelengths outside filter windows.
C     Keep the original grid unchanged unless IRAY > 4.
      call file(runname,ramfile,'fla')
      inquire(file=ramfile,exist=ramexist)
      if(ramexist)then
       open(62,file=ramfile,status='old',iostat=ramio)
       if(ramio.ne.0)stop 'wavesetc: cannot open .fla'
       read(62,*,iostat=ramio)ramnorm
       if(ramio.ne.0)stop 'wavesetc: invalid .fla'
       read(62,*,iostat=ramio)ramiray
       close(62)
       if(ramio.ne.0)stop 'wavesetc: invalid IRAY'
       if(ramiray.gt.4)then
        call file(runname,ramfile,'inp')
        open(62,file=ramfile,status='old',iostat=ramio)
        if(ramio.ne.0)stop 'wavesetc: cannot open .inp'
        read(62,*,iostat=ramio)ramspace
        close(62)
        if(ramio.ne.0)stop 'wavesetc: invalid ISPACE'
        if(ramspace.ne.0.and.ramspace.ne.1)then
         stop 'wavesetc: invalid ISPACE for Raman'
        endif
        if(vkstep.le.0.)stop 'wavesetc: invalid grid step'
C       Extend only if there is a calculation point
C       inside the existing Raman wavelength interval.
        ramneed=.false.
        ramlast=0.2
        do ramj=1,ico
         ramlam=save(ramj)
         if(ramspace.eq.0)ramlam=1.e4/ramlam
         if(ramlam.ge.0.2.and.ramlam.le.1.1)then
          ramlast=max(ramlast,ramlam)
          ramneed=.true.
         endif
        enddo
        if(ramneed)then
         ramn=nint((vkend-vkstart)/vkstep)
         ramntarg=nint((ramlast-0.2)/0.001)
         ramlastidx=-1
C        Target a 1 nm grid in wavelength. Select native table nodes.
         do ramj=0,ramntarg
          ramtarget=0.2+0.001*ramj
          ramcoord=ramtarget
          if(ramspace.eq.0)ramcoord=1.e4/ramtarget
          ramidx=nint((ramcoord-vkstart)/vkstep)
          if(ramidx.ge.0.and.ramidx.le.ramn.and.
     1       ramidx.ne.ramlastidx)then
           vj=vkstart+ramidx*vkstep
           ramlam=vj
           if(ramspace.eq.0)ramlam=1.e4/vj
           if(ramlam.ge.0.2-1.e-7.and.
     1        ramlam.le.ramlast+1.e-7)then
            if(ico.ge.savemax)then
             print*,'wavesetc: SAVE overflow'
             stop 1
            endif
            ico=ico+1
            save(ico)=vj
            ramlastidx=ramidx
           endif
          endif
         enddo
        endif
       endif
      endif

      nco=ico

      if(nco.lt.1.or.nco.gt.savemax)then
       print*,'wavesetc: Invalid candidate count',nco
       stop 1
      endif

C     sort calculation wavelengths into order
440   continue
      flag=.false.
      do 445 i=1,nco-1
        if(save(i).gt.save(i+1))then
         flag=.true.
         temp = save(i)
         save(i)=save(i+1)
         save(i+1)=temp
        endif
445   continue

      if (flag) goto 440

C     Remove duplicates before checking the final grid size.
      vwave(1)=save(1)
      ico=1
      xdiff=0.9*vkstep
      if(xdiff.gt.0.0)then
       do i=2,nco
        test=abs(save(i)-vwave(ico))
        if(test.ge.xdiff)then
         if(ico.ge.mwave)then
          print*,'wavesetc: MWAVE overflow'
          stop 1
         endif
         ico=ico+1
         vwave(ico)=save(i)
        endif
       enddo
       nwave=ico
      else
       if(nco.gt.mwave)then
        print*,'wavesetc: MWAVE overflow'
        stop 1
       endif
       nwave=nco
       do i=1,nwave
        vwave(i)=save(i)
       enddo
      endif

      deallocate(save)


      if(idiag.gt.0)print*,'wavesetc: nwave = ',nwave
      return
      end
