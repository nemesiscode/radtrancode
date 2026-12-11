      subroutine wavesetb(runname,vkstart,vkend,vkstep,nconv,vconv,
     1 fwhm,nwave,vwave)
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
      integer nconv,i,j,k,ico,nco,nwave,j1,j2,nconv1,nsub,jj
      real vwave(mwave),v1,v2,save(300000),temp,vconv(mconv),vcentral
      real xdiff,test,vkstart,vkend,vkstep,fwhm,vfil(1000),dv,vj
      real fil(1000)
      logical flag,wasp
      integer ramnorm,ramiray,ramspace,ramio,ramj,ramn
      integer ramidx,ramlastidx,ramntarg
      real ramlam,ramlast,ramtarget,ramcoord
      logical ramexist,ramneed
      character*100 ramroot,ramfile
      character*200 ramkname
      integer ramlun,ramnpoint,ramnp,ramnt,ramng
      integer ramidgas,ramisogas,ramirec0,ramk
      real ramvmin,ramdelv,ramfwhm,ramdist,ramdiff
      real ramv,ramlmin,ramlmax
      real ramvcen(MAXBIN),rampress(MAXK),ramtemp(MAXK)
      real ramtemp2(MAXK,MAXK),ramgord(MAXG),ramdelg(MAXG)
      logical ramduplicate
      character*100 runname
      integer idiag,iquiet
      common/diagnostic/idiag,iquiet
C     *******************************************************************

C     Set wasp=.true. to enable hybrid k-tables for wasp-43b analysis
      wasp=.false.
      ramroot=runname

C     If k-tables are tabulated on an irregular wavelength grid OR have
C     have been calculated with a built-in instrument function then
C     just set the calculation wavelengths to be the convolution wavelengths

      if(nconv.lt.1.or.nconv.gt.mconv.or.
     1   nconv.gt.300000)then
       print*,'wavesetb: Invalid NCONV',nconv
       stop 1
      endif

      if(wasp)then
       if(idiag.gt.0)print*,'vconv'
       if(idiag.gt.0)print*,nconv
       do i=1,nconv
        if(idiag.gt.0)print*,i,vconv(i)
       enddo
      endif
C     Zero-step k-tables require direct channel calculation.
      if(vkstep.eq.0.0.and.fwhm.ne.0.0)then
       print*,'wavesetb: VKSTEP=0 requires FWHM=0'
       stop 1
      endif

      if(vkstep.lt.0.or.fwhm.eq.0)then
        ico=nconv
        do i=1,nconv
         save(i)=vconv(i)
        enddo 
      else      
       ico = 0
       if(fwhm.lt.0.0)then
        if(vkstep.eq.0) then
         print*,'Cannot use k-tables with vkstep=0 in '
         print*,'conjunction with .fil files'
         stop
        endif
        call file(runname,runname,'fil')
        if(idiag.gt.0)print*,'Reading filter file : ',runname
        open(12,file=runname,status='old')
         read(12,*)nconv1
         if(nconv.ne.nconv1)then
          print*,'Error in wavesetb'
          print*,'Number of channels in filter file not the same as'
          print*,'number of channels is spectral measurement file'
          print*,'nconv1,nconv : ',nconv1,nconv
          stop
         endif
         do 442 k=1,nconv1
          read(12,*)vcentral
          read(12,*)nsub
          if(wasp.and.idiag.gt.0)print*,'vcen,nsub',vcentral,nsub
          if(nsub.gt.1000)then
           print*,'Error in wavesetb: vfil array not big enough'
           print*,nsub
           stop
          endif
          do j=1,nsub
           read(12,*)vfil(j),fil(j)
          enddo

          do 443 i=1,nconv
           dv = abs(vcentral-vconv(i))
           if(idiag.gt.0)print*,vcentral,vconv(i),dv

           if(dv.lt.0.00001)then
            j1=int((vfil(1)-vkstart)/vkstep)-1
            j2=int((vfil(nsub)-vkstart)/vkstep)+1
            v1 = vkstart + (j1-1)*vkstep
            v2 = vkstart + (j2-1)*vkstep
            if(idiag.gt.0)print*,j1,j2,v1,v2
            if(v1.lt.vkstart.or.v2.gt.vkend)then
              if(idiag.gt.0)then
               print*,'Warning from wavesetb'
               print*,'Channel wavelengths not covered by ktables'
               print*,'v1,v2,vkstart,vkend',v1,v2,vkstart,vkend
              endif
            endif
            if(j1.lt.1) j1=1

            do jj=j1,j2
             if(ico.ge.300000)then
              print*,'wavesetb: SAVE overflow'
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

       else

        do 444 i=1,nconv
          j1=int((vconv(i)-0.5*fwhm-vkstart)/vkstep)
          j2=2+int((vconv(i)+0.5*fwhm-vkstart)/vkstep)
          v1 = vkstart + j1*vkstep
          do j=j1,j2
           v2 = v1 + (j-j1)*vkstep
           if(v2.ge.vkstart.and.v2.le.vkend)then
            if(ico.ge.300000)then
             print*,'wavesetb: SAVE overflow'
             stop 1
            endif
            ico = ico+1
            save(ico)=v2
           endif
          end do
444     continue

       endif

      endif
C     Add Raman source wavelengths outside filter windows.
C     Target 1 nm wavelength spacing using native k-table nodes.
      call file(ramroot,ramfile,'fla')
      inquire(file=ramfile,exist=ramexist)
      if(ramexist)then
       open(62,file=ramfile,status='old',iostat=ramio)
       if(ramio.ne.0)stop 'wavesetb: cannot open .fla'
       read(62,*,iostat=ramio)ramnorm
       if(ramio.ne.0)stop 'wavesetb: invalid .fla'
       read(62,*,iostat=ramio)ramiray
       close(62)
       if(ramio.ne.0)stop 'wavesetb: invalid IRAY'
       if(ramiray.gt.4)then
        call file(ramroot,ramfile,'inp')
        open(62,file=ramfile,status='old',iostat=ramio)
        if(ramio.ne.0)stop 'wavesetb: cannot open .inp'
        read(62,*,iostat=ramio)ramspace
        close(62)
        if(ramio.ne.0)stop 'wavesetb: invalid ISPACE'
        if(ramspace.ne.0.and.ramspace.ne.1)then
         stop 'wavesetb: invalid ISPACE for Raman'
        endif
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
         if(vkstep.gt.0.)then
         ramn=nint((vkend-vkstart)/vkstep)
         ramntarg=nint((ramlast-0.2)/0.001)
         ramlastidx=-1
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
C           Give requested channels priority for FWHM=0.
            if(fwhm.eq.0.0)then
             ramduplicate=.false.
             do ramk=1,nconv
              if(abs(vj-vconv(ramk)).lt.0.9*vkstep)then
               ramduplicate=.true.
               exit
              endif
             enddo
             if(ramduplicate)cycle
            endif
            if(ico.ge.300000)then
             print*,'wavesetb: SAVE overflow'
             stop 1
            endif
            ico=ico+1
            save(ico)=vj
            ramlastidx=ramidx
           endif
          endif
         enddo
         else
C        Explicit wavelength grid stored in the first k-table.
         call file(ramroot,ramfile,'kls')
         open(62,file=ramfile,status='old',iostat=ramio)
         if(ramio.ne.0)stop 'wavesetb: cannot open .kls'
         read(62,'(a)',iostat=ramio)ramkname
         close(62)
         if(ramio.ne.0)stop 'wavesetb: invalid .kls'

         ramlun=99
         call read_khead(ramkname,ramlun,ramnpoint,ramvmin,
     1    ramdelv,ramfwhm,ramvcen,ramidgas,ramisogas,
     2    rampress,ramtemp,ramtemp2,ramnp,ramnt,
     3    ramgord,ramdelg,ramng,ramirec0)
         close(ramlun)

         if(ramdelv.gt.0.)then
          stop 'wavesetb: expected explicit k-grid'
         endif
         if(ramnpoint.lt.1)stop 'wavesetb: empty k-grid'
         do ramk=2,ramnpoint
          if(ramvcen(ramk).le.ramvcen(ramk-1))then
           stop 'wavesetb: k-grid must be increasing'
          endif
         enddo

         ramlmin=ramvcen(1)
         ramlmax=ramvcen(ramnpoint)
         if(ramspace.eq.0)then
          if(ramlmin.le.0.)stop 'wavesetb: invalid wavenumber'
          ramv=1.e4/ramlmax
          ramlmax=1.e4/ramlmin
          ramlmin=ramv
         endif

         ramntarg=nint((ramlast-0.2)/0.001)
         ramlastidx=-1
         do ramj=0,ramntarg
          ramtarget=0.2+0.001*ramj
          if(ramtarget.lt.ramlmin-0.0005.or.
     1       ramtarget.gt.ramlmax+0.0005)cycle

C         Select the native node nearest in wavelength.
          ramidx=0
          ramdist=1.e30
          do ramk=1,ramnpoint
           ramv=ramvcen(ramk)
           if(ramspace.eq.0)ramv=1.e4/ramv
           ramdiff=abs(ramv-ramtarget)
           if(ramdiff.lt.ramdist)then
            ramdist=ramdiff
            ramidx=ramk
           endif
          enddo

          if(ramidx.eq.ramlastidx)cycle
          ramlastidx=ramidx
          vj=ramvcen(ramidx)
          ramlam=vj
          if(ramspace.eq.0)ramlam=1.e4/vj
          if(ramlam.lt.0.2-1.e-7.or.
     1       ramlam.gt.ramlast+1.e-7)cycle

C         Preserve observed nodes; avoid near-duplicates.
          ramduplicate=.false.
          do ramk=1,ico
           ramv=save(ramk)
           if(ramspace.eq.0)ramv=1.e4/ramv
           if(abs(ramv-ramlam).le.2.e-7)then
            ramduplicate=.true.
            exit
           endif
          enddo

          if(.not.ramduplicate)then
           if(ico.ge.300000)then
            print*,'wavesetb: SAVE overflow'
            stop 1
           endif
           ico=ico+1
           save(ico)=vj
          endif
         enddo
         endif
        endif
       endif
      endif
      nco=ico

      if(vkstep.eq.0.and.wasp)then
C      hybrid k-tables for WASP-43b tests
        ico=0
        call file(runname,runname,'fil')
        if(idiag.gt.0)print*,'Reading filter file : ',runname
        open(12,file=runname,status='old')
         read(12,*)nconv1
         if(nconv.ne.nconv1)then
          print*,'Error in wavesetb'
          print*,'Number of channels in filter file not the same as'
          print*,'number of channels is spectral measurement file'
          print*,'nconv1,nconv : ',nconv1,nconv
          stop
         endif
         do 543 k=1,nconv1
          read(12,*)vcentral
          read(12,*)nsub
          if(idiag.gt.0)print*,'vcen,nsub',vcentral,nsub
          if(nsub.gt.1000)then
           print*,'Error in wavesetb: vfil array not big enough'
           print*,nsub
           stop
          endif
          do j=1,nsub
           read(12,*)vfil(j),fil(j)
           if(ico.ge.300000)then
            print*,'wavesetb: SAVE overflow'
            stop 1
           endif
           ico=ico+1
           save(ico)=vfil(j)
          enddo
543      continue
         nco=ico
      endif


      if(nco.lt.1.or.nco.gt.300000)then
       print*,'wavesetb: Invalid candidate count',nco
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
C     Copy unique calculation points without exceeding MWAVE.
      if(idiag.gt.0)print*,'nco = ',nco
      vwave(1)=save(1)
      ico=1
      xdiff=0.9*vkstep
      if(fwhm.eq.0.0)xdiff=0.0
      if(fwhm.eq.0.0.or.xdiff.gt.0.0)then
       do i=2,nco
        test=abs(save(i)-vwave(ico))
        if(fwhm.eq.0.0.and.test.eq.0.0)cycle
        if(test.ge.xdiff)then
         if(ico.ge.mwave)then
          print*,'wavesetb: MWAVE overflow'
          stop 1
         endif
         ico=ico+1
         vwave(ico)=save(i)
        endif
       enddo
       nwave=ico
      else
       if(nco.gt.mwave)then
        print*,'wavesetb: MWAVE overflow'
        stop 1
       endif
       nwave=nco
       do i=1,nwave
        vwave(i)=save(i)
       enddo
      endif

      if(wasp)then
       if(idiag.gt.0)print*,'nwave = ',nwave
       do i=1,nwave
        if(idiag.gt.0)print*,i,vwave(i)
       enddo
      endif

      if(idiag.gt.0)print*,'nwave = ',nwave
      do i=1,nwave
        if(idiag.gt.0)print*,i,vwave(i)
      enddo

      if(idiag.gt.0)print*,'wavesetb: nwave = ',nwave
      return
      end
