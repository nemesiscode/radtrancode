      subroutine readapriori(opfile,lin,lpre,xlat,npro,nvar,varident,
     1  varparam,jsurf,jalb,jxsc,jtan,jpre,jrad,jlogg,jfrac,nx,x0,
     2  sx,lx)
C     $Id:
C     ****************************************************************
C     Subroutine to read in apriori vector and covariance matrix
C
C     Input variables
C	opfile		character*100	root name of run.
C	lin		integer		Indicates if previous retrieval
C					to be used as a priori for new
C					retrieval
C	lpre		integer		Previous retrieval unit number
C	xlat		real		Required latitude
C	npro		integer		Number if vertical levels in .prf
C
C     Output variables
C	nvar		integer		Number of variable profiles
C					(including T, vmr and cloud)
C	varident(mvar,3)integer		identity of constituent to 
C  					retrieved and how it is represented
C					First and second column contains
C					identity. Third column contains:
C					0 read in new profile and error
C					1 read in deep, fsh, knee
C					2 scale profile in .ref file.
C       varparam(mvar,mparam) integer   Additional parameters constraining
C					 profile.
C	jsurf		integer		Position of surface temperature 
C					element (if included)
C 	jalb		integer		Position of start of surface
C					albedo spectrum
C 	jxsc		integer		Position of start of x-section
C					spectrum
C	jtan		integer		Position of tangent altitude
C					correction
C	jpre		integer		Position of ref. tangent  pressure
C       jrad            integer         Position of radius of planet
C       jlogg           integer         Position of surface log_10(g) of planet
C       jfrac		integer		Position of fractional coverage
C	nx 		integer 	number of elements in state vector
C	x0(mx)		real		a priori vector
C	sx(mx,mx)	real		a priori covariance matrix
C	lx(mx)		integer		Log flag. 0 if real number
C						  1 if log number 
C	csx(mvar)	real		Ratio volume of shell/total volume of particle
C					for Maltmieser coated sphere model
C					For homogeneous sphere model, csx(ivar)=-1  
C
C     N.B. In this code, the apriori and retrieved vectors x are usually 
C     converted to logs, all except for temperature and fractional scale
C     heights
C     This is done to reduce instabilities when different parts of the
C     vectors and matrices hold vastly different sized properties. e.g. 
C     cloud x-section and base height.
C 
C     Original:	Pat Irwin		10/10/03
C     31/10/03 PGJI Revised to limit the smallest off-diagonal element in 
C                   sx to be greater than sx(i,i)*sx(j,j)*SXMINFAC. This
C                   was done because when inverting sx before, 
C                   instabilities crept in when sx contained very 
C		    small, but not quite zero off-diagonal elements!
C
C     ****************************************************************

      implicit none

      integer i,j,ix,jx,np,maxlat,k
      integer nmode,nwave,max_mode, max_wave,icloud
      integer jfracx,mlong
      parameter (max_mode = 10)
      parameter (max_wave = 1000, mlong=20)
      parameter(maxlat=100)

C     ****************************************************************
      include '../radtran/includes/arrdef.f'
      include '../radtran/includes/planrad.f'
      include '../radtran/includes/emcee.f'
      include 'arraylen.f'
C     ****************************************************************

      integer, intent(in) :: lin,lpre,npro
      real, intent(in) :: xlat
      integer,intent(out) :: nvar,lx(mx),varident(mvar,3),jfrac
      integer,intent(out) :: jsurf,jalb,jxsc,jtan,jpre,jrad,jlogg,nx
      real,intent(out) :: x0(mx),sx(mx,mx),varparam(mvar,mparam)

      real xbase,ebase
      real xsec(max_mode,max_wave,2),wave(max_wave)
      real err,err1,ref1,pref(maxpro),xcol
      real eref(maxlat,maxpro),reflat(maxlat),htan,htop,etop
      real dhsphere(maxpro,mlong),hfrac(mlong),efrac,ptop
      real delp,xfac,pknee,eknee,edeep,xdeep,xlatx,xlonx,pshld
      real xstep,estep,efsh,xfsh,flat,hknee,pre,flat1,dlat
      real ref(maxlat,maxpro),clen,SXMINFAC,arg,valb,alb,refp,errp
      real xknee,xrh,erh,xcdeep,ecdeep,radius,Grav,plim
      real xcwid,ecwid,ptrop,refradius,xsc,ascat,escat,shape,eshape
      real clen1,clen2,press1,press2,clen3,xmid,emid,pstrat
      real pbot,ebot,xscale,exscale,yfsh,eyfsh,xptop,eptop
      real xcdeep1,xcdeep2,xfsh1,xfsh2,ecdeep1,ecdeep2
      real efsh1,efsh2,xpknee,epknee
      integer nlong,ilong,ipar,k1,k2
      parameter (Grav=6.672E-11)
C     SXMINFAC is minimum off-diagonal factor allowed in the
C     a priori covariance matrix
      parameter (SXMINFAC = 0.001)
      real varparamx(mvar,mparam),xnx(mx),sxx(mx,mx),xdiff
      integer ivar,nlevel,jsurfx,icont,j446,ik
      integer jalbx,jtanx,jprex,jradx,jlat,ilat,nlat
      integer nprox,nvarx,varidentx(mvar,3),ioffx,ivarx
      integer npx,ioff,icond,npvar,jloggx,iplanet,jxscx,jlev
      character*100 opfile,buffer,ipfile,runname,rifile,xscfil
      integer nxx,nsec,ncont1,nlay,tmp,iex,nc
      real nr1(mx),ni1(mx),yi,yr
      real xwid,ewid,y,y0,lambda0,vi(mx),vtmp(mx),xt(mx)
      real xwid1,ewid1,xlim1,xlim2,elim1,elim2,vx(mx)
      real r0,er0,dr,edr,vm,nm,nmshell,nimag,delv,xy,v0
      real xldeep,eldeep,xlhigh,elhigh,arg1,nimag1
      real v1,v1err,v2,v2err,p1,p1err,p2,p2err,p3
      real tau0,ntemp,teff,alpha,T0,xf,exf
      real etau0,entemp,eteff,ealpha,eT0,xwidbase
      real csx,cserr,nimagshell,errshell,flon
      real flon1,dlon,dlong,xpc,xlapse,ywid,eywid
      logical filexist
      integer i1,j1,nlocation,ilocation
      integer nlen,il,ip,jl,jp
      real tmpgrid(mparam),findgen(mparam),yout
      real xc1,xc2

C     diag_com.f -- idiag, iquiet, iprint
      include "../common_blocks/diag_com.f"

      common/model446/j446
      common/passwave/vx

C     Initialise a priori parameters
      do i=1,mx
       x0(i)=0.0
       lx(i)=0
       do j=1,mx
        sx(j,i)=0.
       end do
      end do
      jsurf = -1
      jalb = -1
      jxsc = -1
      jtan = -1
      jpre = -1
      jrad = -1
      jlogg = -1
      jfrac = -1
      j446 = -1
      runname=opfile

C     Pass jrad and jlogg to planrad common block
      jradf=jrad
      jloggf=jlogg

      call file(opfile,opfile,'apr')
      open(27,file=opfile,status='old')

      read(27,1)buffer
1     format(a)
    
      read(27,*)nvar			! Number of variable profiles
      if(idiag.gt.0)print*,'Reading in ',nvar,' variables'
      if(nvar.gt.mvar) then
       print*,'Readapriori: NVAR can not be greater than MVAR'
       print*,nvar,mvar
       error stop 1
      endif

C     varident(ivar,1-2) holds the identity of the profile. The default is gas
C     ID and ISO, e.g. 6 1.
C     if varident(ivar,1) = 0, then the profile holds temperature
C     if varident(ivar,1) < 0, then the profile holds cloud opacity with
C     icont = abs(varident(ivar,1))

C     varident(ivar,3) holds how the profile is to be read in
C     0 read in new profile and error as a function of pressure
C     1 read in deep, fsh, knee
C     2 scale profile in .ref file.
C     3 scale profile in .ref file by the exponent of a number.


      nx = 0 
      do 10 ivar=1,nvar
         csx = -1.0			!particles are assumed to be homogeneous by default
         read(27,*)(varident(ivar,j),j=1,3)
         if(varident(ivar,1).le.100)then
C          parameter must be an atmospheric one.

           if(varident(ivar,3).eq.0)then
C          ********* continuous profile ************************
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,*)nlevel,clen
             if(nlevel.ne.npro)then
              print*,'profiles must be listed on same grid as .prf'
              error stop 1
             endif
             do 20 i=1,nlevel
              read(28,*)pref(i),ref(1,i),eref(1,i)
              ix = i+nx
C             For vmrs and cloud density always hold the log. 
C             Avoids instabilities arising from greatly different profiles 
C             such as T and vmrs
              if(varident(ivar,1).eq.0)then
C              *** temperature, leave alone ****
                x0(ix) = ref(1,i)
                if(MCMCflag.eq.1) x0(ix)=MCMCtemp(i)
               err = eref(1,i)
              else
C              **** vmr, cloud, para-H2 , fcloud, take logs ***
               if(ref(1,i).gt.0.0) then
                 x0(ix) = alog(ref(1,i)) 
                 lx(ix)=1
               else 
                 print*,'Error in readapriori.f. Cant take log of zero'
                 print*,i,ref(i,i)
                 error stop 1
               endif
               err = eref(1,i)/ref(1,i)
              endif
              sx(ix,ix)=err**2

20           continue
             close(28)
             do i = 1,nlevel
              ix = nx + i         
              do j = i+1,nlevel
               jx = nx + j
               if(pref(i).lt.0.0) then
                 print*,'Error in readapriori.f. A priori file '
                 print*,'must be on pressure grid '
                 error stop 1
               endif            
               delp = log(pref(j))-log(pref(i))
               
               arg = abs(delp/clen)
               xfac = exp(-arg)
C               xfac = exp(-arg*arg)
               if(xfac.ge.SXMINFAC)then  
                sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                sx(jx,ix) = sx(ix,jx)
               endif
              enddo
             enddo

             nx = nx + nlevel

           elseif (varident(ivar,3).eq.-1)then
C          * continuous cloud, but cloud retrieved as particles/cm3 rather than 
C          * particles per gram to decouple it from pressure.
C          ********* continuous particles/cm3 profile ************************
             if(varident(ivar,1).ge.0)then
               print*,'readapriori.f error.'
               print*,'This model type is only for use with clouds'
               error stop 1
             endif

             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,*)nlevel,clen
             if(nlevel.ne.npro)then
              print*,'profiles must be listed on same grid as .prf'
              error stop 1
             endif
             do 47 i=1,nlevel
              read(28,*)pref(i),ref(1,i),eref(1,i)
              ix = i+nx
C              **** cloud,take logs ***
               if(ref(1,i).gt.0.0) then
                 x0(ix) = alog(ref(1,i)) 
                 lx(ix)=1
               else 
                 print*,'Error in readapriori.f. Cant take log of zero'
                 print*,i,ref(i,i)
                 error stop 1
               endif
               err = eref(1,i)/ref(1,i)
               sx(ix,ix)=err**2
47           continue
             close(28)
             do i = 1,nlevel
              ix = nx + i         
              do j = i+1,nlevel
               jx = nx + j
               if(pref(i).lt.0.0) then
                 print*,'Error in readapriori.f. A priori file '
                 print*,'must be on pressure grid '
                 error stop 1
               endif            
               delp = log(pref(j))-log(pref(i))
               
               arg = abs(delp/clen)
               xfac = exp(-arg)
               if(xfac.ge.SXMINFAC)then  
                sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                sx(jx,ix) = sx(ix,jx)
               endif
              enddo
             enddo

             nx = nx + nlevel


           elseif (varident(ivar,3).eq.1)then
C            ******** profile held as deep amount, fsh and knee pressure ** 
C            Read in xdeep,fsh,pknee
             read(27,*)pknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
	       lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif(varident(ivar,3).eq.2)then
C            **** Simple scaling factor of reference profile *******
C            Read in scaling factor
             ix = nx+1
             read(27,*)x0(ix),err
             sx(ix,ix) = err**2

             nx = nx+1

           elseif(varident(ivar,3).eq.3)then
C            **** Exponential scaling factor of reference profile *******
C            Read in scaling factor
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

             nx = nx+1

           elseif (varident(ivar,3).eq.4)then
C            ******** profile held as deep amount, fsh and VARIABLE knee press
C            Read in xdeep,fsh,pknee
             read(27,*)pknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2
             ix = nx+3
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             nx = nx+3

           elseif(varident(ivar,3).eq.5)then
C           *********** a priori profile is continuous and varies with latitude
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,*)nlevel,nlat,clen
             if(nlevel.ne.npro)then
              print*,'profiles must be listed on same grid as .prf'
              error stop 1
             endif
             do 26 ilat=1,nlat
              read(28,*)reflat(ilat)
              do 25 i=1,nlevel
               read(28,*)pref(i),ref(ilat,i),eref(ilat,i)
25            continue
26           continue
             
             jlat=0
             do 37 ilat=1,nlat-1
              if(xlat.ge.reflat(ilat).and.xlat.lt.reflat(ilat+1))then
               flat = (xlat-reflat(ilat))/(reflat(ilat+1)-reflat(ilat))
               jlat = ilat 
              endif
37           continue
           
             if(jlat.lt.1)then
              print*,'Error in readapriori'
              print*,'Apriori file does not cover latitude range'
              print*,nlat
              print*,(reflat(i),i=1,nlat)
              error stop 1
             endif
             
             do 27 i=1,nlevel
              ix = i+nx
C             For vmrs and cloud density always hold the log. 
C             Avoids instabilities arising from greatly different profiles 
C             such as T and vmrs
              ref1 = (1.0-flat)*ref(jlat,i)+flat*ref(jlat+1,i)
              err1 = (1.0-flat)*eref(jlat,i)+flat*eref(jlat+1,i)              
              if(varident(ivar,1).eq.0)then
C              *** temperature, leave alone ****
               x0(ix) = ref1
               err = err1
              else
C              **** vmr, cloud, para-H2 , fcloud, take logs ***
               if(ref1.gt.0)then
                  x0(ix) = alog(ref1)
                  lx(ix)=1
               else
                  print*,'Error in readapriori - ref1 must be > 0'
                  error stop 1
               endif
               err = err1/ref1
              endif
              sx(ix,ix)=err**2

27           continue
             close(28)

             do i = 1,nlevel
              ix = nx + i         
              do j = i+1,nlevel
               jx = nx + j         
               delp = alog(pref(j))-alog(pref(i))
               arg = abs(delp/clen)
               xfac = exp(-arg)
C               xfac = exp(-arg*arg)
               if(xfac.ge.SXMINFAC)then  
                sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                sx(jx,ix) = sx(ix,jx)
               endif
              enddo
             enddo

             nx = nx + nlevel

           elseif(varident(ivar,3).eq.6)then
C           Venus-type cloud profile. Needs a reference height,
C           integrated optical depth above that height and a cloud
C           scale height (km)

C            Read in xdeep,fsh,pknee
             read(27,*)hknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             varparam(ivar,1) = hknee
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif (varident(ivar,3).eq.7)then
C            ******** profile held as a value at a certain pressure and 
C            ******** fractional scale height 
C            Read in xknee,fsh,pknee
             read(27,*)pknee
             read(27,*)xknee,eknee
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xknee
              err = eknee
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xknee.gt.0)then
                x0(ix)=alog(xknee)
                lx(ix)=1
              else
                print*,'Error in readapriori - xknee must be > 0'
                error stop 1
              endif
              err = eknee/xknee
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif (varident(ivar,3).eq.8)then
C            ******** profile held as value at a VARIABLE knee pressure
C            ******** plus a fractional scale height. Below the knee
C            ******** pressure the profile is set to zero - a simple
C            ******** cloud in other words!
C            Read in xdeep,fsh,pknee
             read(27,*)pknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2
             ix = nx+3
             if(pknee.gt.0)then
                x0(ix)=alog(pknee)
                lx(ix)=1
             else
                print*,'Error in readapriori - pknee must be > 0'
                error stop 1
             endif
             sx(ix,ix) = (eknee/pknee)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.9)then
C            ******** cloud profile held as total optical depth plus
C            ******** base height and fractional scale height. Below the knee
C            ******** pressure the profile is set to zero - a simple
C            ******** cloud in other words!
C            Read in xdeep,fsh,pknee
             read(27,*)hknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             ix = nx+1
             if(MCMCflag.eq.1)then
              if(varident(ivar,1).eq.-1)then
               hknee = MCMChknee
               xdeep = MCMCdeep
               xfsh = MCMCfsh
              else
               hknee = MCMChknee2
               xdeep = MCMCdeep2
               xfsh = MCMCfsh2
              endif

              eknee = 0.5*MCMChknee
              edeep = 0.5*MCMCdeep
              efsh = 0.5*MCMCfsh
             endif

             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2
             ix = nx+3
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             nx = nx+3

           elseif (varident(ivar,3).eq.10)then
C            Variable condensible gas and associated cloud
             read(27,*)xdeep,edeep
             read(27,*)xrh,erh
             read(27,*)xcdeep,ecdeep
             read(27,*)xfsh,efsh
             read(27,*)varparam(ivar,1) 

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+3
             if(xcdeep.gt.0.0)then
                x0(ix)=alog(xcdeep)
                lx(ix)=1
             else
                print*,'Error in readapriori. xcdeep must be > 0.0'
                error stop 1
             endif
             err = ecdeep/xcdeep
             sx(ix,ix)=err**2

             ix = nx+4
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx=nx+4


           elseif (varident(ivar,3).eq.11)then
C            Variable deep abundance and relative humidity
             read(27,*)xdeep,edeep
             read(27,*)xrh,erh
C            read flag to say if you want the RH to apply at all levels (0)
C                                  or only above the condensation level (1)
             read(27,*)icond

             varparam(ivar,1)=icond

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             nx=nx+2

           elseif (varident(ivar,3).eq.12)then
C            ** profile held as peak amount, pressure and FWHM (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3


           elseif (varident(ivar,3).eq.13)then
C            ** profile held as peak amount, pressure and FWHM (Lorentzian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3


           elseif (varident(ivar,3).eq.14)then
C            ** profile held as peak OD, altitude and FWHM (km) (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)hknee,eknee
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3


           elseif (varident(ivar,3).eq.15)then
C            ** profile held as peak amount, pressure and FWHM (Lorentzian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)hknee,eknee
             read(27,*)xwid,ewid

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2


             ix = nx+2
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.16)then
C            ** profile held as amount at certain pressure with specified
C            lapse rate above and below
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xldeep,eldeep
             read(27,*)xlhigh,elhigh

             ix = nx+1

             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif

             sx(ix,ix)=err**2


             ix = nx+2
             x0(ix) = alog(pknee)
             sx(ix,ix) = (eknee/pknee)**2
             lx(ix)=1

             ix = nx+3
             x0(ix) = alog(xldeep)
             lx(ix)=1

             sx(ix,ix) = (eldeep/xldeep)**2

             ix = nx+4
             x0(ix) = alog(xlhigh)
             lx(ix)=1

             sx(ix,ix) = (elhigh/xlhigh)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.17)then
C            ******** profile held as a value at a certain pressure and 
C            ******** fractional scale height, limited at pressures
C            ******** less than that specified 
C            Read in xknee,fsh,pknee,plim
             read(27,*)pknee,plim
             read(27,*)xknee,eknee
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             varparam(ivar,2) = plim
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xknee
              err = eknee
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xknee.gt.0)then
                x0(ix)=alog(xknee)
                lx(ix)=1
              else
                print*,'Error in readapriori - xknee must be > 0'
                error stop 1
              endif
              err = eknee/xknee
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif (varident(ivar,3).eq.18)then
C            ******** profile held as a value at a certain pressure and 
C            ******** fractional scale height. vmr is constant at altitudes
C	     ******** above the reference level. 
C            Read in xknee,fsh,pknee
             read(27,*)pknee
             read(27,*)xknee,eknee
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xknee
              err = eknee
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xknee.gt.0)then
                x0(ix)=alog(xknee)
                lx(ix)=1
              else
                print*,'Error in readapriori - xknee must be > 0'
                error stop 1
              endif
              err = eknee/xknee
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2


           elseif (varident(ivar,3).eq.19)then
C            ******** cloud profile held as total optical depth plus
C            ******** base height and fractional scale height. Below the knee
C            ******** pressure the profile is set to zero - a simple
C            ******** cloud in other words! However, in this model, the 
C            ******** opacity is forced to zero at pressures  < 0.1 atm
C            ******** using a cut-off parameter
C            Read in xdeep,fsh,pknee
             read(27,*)hknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             read(27,*)xcwid,ecwid

             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2

             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             ix = nx+3
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             ix = nx+4
             if(xcwid.gt.0.0)then
               x0(ix) = alog(xcwid)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcwid must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecwid/xcwid)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.20)then
C            ******** profile held as deep amount, fsh, knee pressure
C            ******** and tropopause cut-off pressure 
C            Read in xdeep,fsh,pknee,ptrop
             read(27,*)pknee,ptrop
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             varparam(ivar,2) = ptrop
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
	       lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif (varident(ivar,3).eq.21)then
C            ******** cloud profile held as total optical depth plus
C            ******** base height. Below the knee
C            ******** pressure the profile is set to zero
C            ******** Fractional scale height is scaled from that
C            ******** guessed by the radius of the associated size
C            ******** distribution in the 444/445 section.
C            Read in xdeep,fsh,pknee
             read(27,*)hknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,refradius
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             varparam(ivar,1)=xfsh
             varparam(ivar,2)=refradius

             nx = nx+2

           elseif (varident(ivar,3).eq.22)then
C           Parameterised Brown Dwarf T-profile
C            Read in tau0, n, Teff, alpha, T0
             read(27,*)tau0,etau0
             read(27,*)ntemp,entemp
             read(27,*)teff,eteff
             read(27,*)alpha,ealpha
             read(27,*)T0,eT0
             ix=nx+1
             x0(ix)=alog(tau0)
             lx(ix)=1
             err = etau0/tau0
             sx(ix,ix)=err**2
             ix=nx+2
             x0(ix)=alog(ntemp)
             lx(ix)=1
             err = entemp/ntemp
             sx(ix,ix)=err**2
             ix=nx+3
             x0(ix)=alog(teff)
             lx(ix)=1
             err = eteff/teff
             sx(ix,ix)=err**2
             ix=nx+4
             x0(ix)=alog(alpha)
             lx(ix)=1
             err = ealpha/alpha
             sx(ix,ix)=err**2
             ix=nx+5
             x0(ix)=alog(T0)
             lx(ix)=1
             err = eT0/T0
             sx(ix,ix)=err**2

             nx=nx+5

           elseif ( (varident(ivar,3).eq.23) .or. 
     >              (varident(ivar,3).eq.26) ) then
C            ******** 2 point gradient profile (NAT)
c		Profile is defined by two (p,v) points, with a linear gradient (in log p)
c		in between. The low pressure point is at (p1,v1) and the high pressure point 
c		is at (p2,v2). 
c		23: Profile is constant above/below this gradient region (i.e.
c		p<p1 v=v1 and p>p2 v=v2.) 
c		26: Profile is constant above this gradient region and zero below (i.e.
c		p<p1 v=v1 and p>p2 v=0.) 
c		All variable are retrieved. 
c		Not yet fully implemented for T	
             read(27,*) v1,v1err
             read(27,*) p1,p1err
             read(27,*) v2,v2err
             read(27,*) p2,p2err
             if (p1.gt.p2)then
               print*,'Error p1 should be less than p2'
               error stop 1
             endif
c            ** param1 (low pressure limit)
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)= v1
              err   = v1err
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(v1.gt.0.0)then
                x0(ix)=alog(v1)
                lx(ix)=1
              else
                print*,'Error in readapriori. v1 must be > 0.0'
                error stop 1
              endif
              err = v1err/v1
             endif
             sx(ix,ix)=err**2
c            ** param2 (low pressure transition pressure)
             ix = nx+2
             if(p1.gt.0.0)then
                x0(ix)=alog(p1)
                lx(ix)=1
             else
                print*,'Error in readapriori. p1 must be > 0.0'
                error stop 1
             endif
             err = p1err/p1
             sx(ix,ix)=err**2
c            ** param3 (high pressure limit)
             ix = nx+3
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)= v2
              err   = v2err
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(v2.gt.0.0)then
                x0(ix)=alog(v2)
                lx(ix)=1
              else
                print*,'Error in readapriori. v2 must be > 0.0'
                error stop 1
              endif
              err = v2err/v2
             endif
             sx(ix,ix)=err**2
c            ** param4 (high pressure transition pressure)
             ix = nx+4
             if(p2.gt.0.0)then
                x0(ix)=alog(p2)
                lx(ix)=1
             else
                print*,'Error in readapriori. p must be > 0.0'
                error stop 1
             endif
             err = p2err/p2
             sx(ix,ix)=err**2
             
             nx = nx+4

           elseif (varident(ivar,3).eq.24)then
C            ******** profile held as variable knee pressure, one fixed value below knee and other fixed value above knee (REVIEW THIS IF DOING TEMP RETRIEVALS)
C            Read in xdeep,fsh,pknee
             read(27,*)pknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xstep,estep
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xstep.gt.0.0)then
               x0(ix) = alog(xstep)
               lx(ix)=1
             else
               print*,'Error in readapriori - xstep must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (estep/xstep)**2
             ix = nx+3
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.25)then
C           Continuous profile but represented with fewer points than in .prf to achieve 
C           implicit smoothing and faster retrieval times
C            Read in number of points and any cross-correlation


             do i=1,np
C             References to pref can probably be removed entirely from this section,
C             but this is a temporary fix just to get rid of compiler issues
              pref(i)=0
             enddo
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
C            np = number of points over which to retrieve profile (as opposed to npro which is total number of points in .prf)
C            nlay = number of homogeneous layers in .drv file
             read(28,*)np,clen,nlay
             varparam(ivar,1)=np
             varparam(ivar,2)=nlay
             if(np.gt.npro)then
              print*,'Error readapriori:'
              print*,'np > npro'
              error stop 1
             endif
             do i=1,np
              read(28,*)pknee,xdeep,edeep  !pressure, aerosol density, error
              pref(i)=pknee
              ix = i+nx
C             For vmrs and cloud density always hold the log. 
C             Avoids instabilities arising from greatly different profiles 
C             such as T and vmrs
              if(varident(ivar,1).eq.0)then
C              *** temperature, leave alone ****
               x0(ix)=xdeep
               sx(ix,ix)=edeep**2
              else
C              **** vmr, cloud, para-H2 , fcloud, take logs ***
               if(pknee.lt.0.0) then
                 print*,'Error in readapriori.f.'
                 print*,'Cannot have negative pressures'
                 error stop 1
               endif
               if(xdeep.lt.0.0) then
                 print*,'Error in readapriori.f.'
                 print*,'Cannot take log of negative values'
                 error stop 1
               endif
               x0(ix)=alog(xdeep)
               sx(ix,ix)=(edeep/xdeep)**2
               lx(ix)=1
              endif
              varparam(ivar,i+2)=pknee

             enddo
             close(28)


c             print*,'pref = ', pref
c             stop

             do i = 1,np
              ix = nx + i         
              do j = i+1,np
               jx = nx + j
               if(pref(i).lt.0.0) then
                 print*,'Error in readapriori.f. A priori file '
                 print*,'must be on pressure grid '
                 error stop 1
               endif
               if(np.gt.mparam-2)then
                print*,'Error readapriori.f: np + 2 > MPARAM'
                print*,'Either reduce value of np in ',ipfile
                print*,'or increase value of MPARAM (arraylen.f)'
                print*,np,MPARAM
                error stop 1
               endif            
               delp = log(varparam(ivar,j+2))-log(varparam(ivar,i+2))
               
               arg = abs(delp/clen)
               xfac = exp(-arg)
C               xfac = exp(-arg*arg)
               if(xfac.ge.SXMINFAC)then  
                sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                sx(jx,ix) = sx(ix,jx)
               endif
              enddo
             enddo

             nx=nx+np

C            Write out pressure.lay for layer splitting in .drv file according to pressure grid specified in this parametrisation
C            Note that if more than one VARIDENT(IVAR,3) = 25 profile to be retrieved, pressure.lay will only be computed for the first profile listed in jupiter.apr
C            Therefore if more than one VARIDENT(IVAR,3) = 25 profile to be retrieved, best to make the first profile the one with the highest pressure resolution
             inquire(file='pressure.lay',exist=filexist)
             if(filexist.eqv..FALSE.)then
              print*,'readapriori: updating pressure.lay file'
              open(901,file='pressure.lay',status='unknown')
               write(901,*)'*********Header***********'
               write(901,*)nlay
               if(mod(nlay,np-1).eq.0)then
                do i=3,np+1
                 delp = log(varparam(ivar,i+1))-log(varparam(ivar,i))
                 write(901,*)varparam(ivar,i)
                 tmp = nlay/(np-1)
                 do j=1,tmp-1
                  write(901,*)exp(log(varparam(ivar,i)) + j*delp/tmp)
                 enddo
                enddo
               else
C               Interpolate homogeneous levels from pressure grid
                do i=1,np
                 tmpgrid(i) = log(varparam(ivar,i+2))
                 findgen(i) = float(i-1)
                enddo
                do i=1,nlay
                 call verint(findgen,tmpgrid,np,yout,
     1                        (i-1)*(findgen(np)/float(nlay)))
                 if(idiag.gt.0)then
                  print*,i,(i-1)*(findgen(np)/float(nlay)),exp(yout)
                 endif
                 write(901,*)exp(yout)
                enddo
               endif
              close(901)
             endif

           elseif (varident(ivar,3).eq.27) then
C            step profile
             read(27,*)pknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xstep,estep

c		 xn1=log(deep)		[=unlogged deep value if temperature]
c		 xn2=log(shallow)		[=unlogged shallow value if temperature]
c		 xn3=log(knee pressure)             

c		 ** Deep value **
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)= xdeep
              err   = edeep
             else
C             *** vmr take logs *********
              if(xdeep.gt.0.0)then
                x0(ix) = alog(xdeep)
                lx(ix) = 1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             
c		 ** Shallow value **
             ix = nx+2
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix) = xstep
              err    = estep
             else
C             *** vmr take logs *********
              if(xstep.gt.0.0)then
                x0(ix) = alog(xstep)
                lx(ix) = 1
              else
                print*,'Error in readapriori. xstep must be > 0.0'
                error stop 1
              endif
              err = estep/xstep
             endif
             sx(ix,ix)=err**2
             
C		 ** Knee **
             ix = nx+3
             x0(ix) = alog(pknee)
             lx(ix) = 1
             sx(ix,ix) = (eknee/pknee)**2

             nx = nx+3

           elseif(varident(ivar,3).eq.28) then
C          Modify one element of a profile

            ix = nx+1
            read(27,*)jlev
            varparam(ivar,1) = jlev
            read(27,*)refp,errp

            if(varident(ivar,1).eq.0)then
c             *** temperature, leave alone ***
              x0(ix) = refp
              err = errp 
            else
c             *** vmr, cloud, para-H2 , fcloud, take logs ***
              if(refp.gt.0.0)then
                x0(ix) = alog(refp)
                lx(ix)=1
              else
                 print*,'Error in readapriori.f. Cant take log of zero'
                 print*,refp
                 error stop 1
              endif
              err = errp/refp
            endif
    
            sx(ix,ix) = err**2
            nx = nx+1


           elseif(varident(ivar,3).eq.29)then
C          ***** multiple continuous profiles at different locations  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,*)nlocation,nlevel,clen
             if(nlevel.ne.npro)then
              print*,'profiles must be listed on same grid as .prf'
              error stop 1
             endif
             if(2*nlocation+1.gt.mparam)then
              print*,'2*nlocation+1 > mparam',nlocation,mparam
              print*,'Need to reduce nlocation or increase mparam'
              error stop 1
             endif
             varparam(ivar,1)=nlocation
             i=2
             do 201 ilocation=1,nlocation
C             Read in latitude/longitude
              read(28,*)flat,flon
              varparam(ivar,i)=flat
              varparam(ivar,i+1)=flon
              i=i+2
201          continue

             do 202 ilocation=1,nlocation
C             Read in apriori fraction
              do 203 i=1,nlevel
               read(28,*)pref(i),ref(1,i),eref(1,i)
               ix = i+nx
C              For vmrs and cloud density always hold the log. 
C              Avoids instabilities arising from greatly different profiles 
C              such as T and vmrs
               if(varident(ivar,1).eq.0)then
C               *** temperature, leave alone ****
                x0(ix) = ref(1,i)
                err = eref(1,i)
               else
C               **** vmr, cloud, para-H2 , fcloud, take logs ***
                if(ref(1,i).gt.0.0) then
                  x0(ix) = alog(ref(1,i)) 
                  lx(ix)=1
                else 
                  print*,'Error in readapriori.f. Cant take log of zero'
                  print*,i,ref(i,i)
                  error stop 1
                endif
                err = eref(1,i)/ref(1,i)
               endif
               sx(ix,ix)=err**2

203           continue

              do i = 1,nlevel
               ix = nx + i 
               do j = i+1,nlevel
                jx = nx + j
                if(pref(i).lt.0.0) then
                  print*,'Error in readapriori.f. A priori file '
                  print*,'must be on pressure grid '
                  error stop 1
                endif            

                delp = log(pref(j))-log(pref(i))
                
                arg = abs(delp/clen)
                xfac = exp(-arg)
C                xfac = exp(-arg*arg)
                if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
                endif
               enddo
              enddo

              nx=nx+nlevel

202          continue

C             nx=nx+nlevel


           elseif(varident(ivar,3).eq.30)then
C          ***** inhomogeneous disc model 1  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'Model 30'
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,1)buffer
             if(buffer(1:2).eq.'Ex')then
              iex=1
              read(28,*)nlong,nlevel,clen1,clen2
             else
              iex=0
              read(buffer,*)nlong,nlevel,clen1,clen2
             endif
             if(idiag.gt.0)print*,'iex = ',iex
             if(idiag.gt.0)print*,nlong,nlevel,clen1,clen2
             if(nlevel+2.gt.mparam)then
              print*,'nlevel+2 > mparam',
     1         nlevel+2,mparam
              print*,'Need to reduce nlong,nlevel or increase mparam'
              error stop 1
             endif
             varparam(ivar,1)=nlong*nlevel
             varparam(ivar,2)=nlevel
             ipar=3
             ix=nx
             do 303 i=1,nlevel
              if(iex.eq.0)then
               read(28,*)pref(i),(dhsphere(i,j),j=1,nlong),
     1         eref(1,i)
              else
               read(28,*)pref(i),(dhsphere(i,j),j=1,nlong),
     1         (eref(j,i),j=1,nlong)
              endif
              varparam(ivar,ipar)=pref(i)
              ipar=ipar+1
              do 304 j=1,nlong
               ix=nx + (j-1)*nlevel+i
C              For vmrs and cloud density always hold the log. 
C              Avoids instabilities arising from greatly different profiles 
C              such as T and vmrs
               if(varident(ivar,1).eq.0)then
C               *** temperature, leave alone ****
                x0(ix) = dhsphere(i,j)
                if(iex.eq.0)then
                 err = eref(1,i)
                else
                 err = eref(j,i)
                endif
               else
C               **** vmr, cloud, para-H2 , fcloud, take logs ***
                if(dhsphere(i,j).gt.0.0) then
                  x0(ix) = alog(dhsphere(i,j)) 
                  lx(ix)=1
                else 
                  print*,'Error in readapriori.f. Cant take log of zero'
                  print*,i,dhsphere(i,j)
                  error stop 1
                endif
                if(iex.eq.0)then
                 err = eref(1,i)/dhsphere(i,j)
                else
                 err = eref(j,i)/dhsphere(i,j)
                endif
               endif
               sx(ix,ix)=err**2
304           continue
303          continue
             read(28,*)xpc
             close(28)
             varparam(ivar,ipar)=xpc

             nlen = nlong*nlevel
             dlong = 360.0/float(nlong)
             do 405 i=1,nlen
              ip = i-nlevel*int((float(i)-0.5)/float(nlevel))
              il = 1 + int((float(i)-0.5)/float(nlevel))
              ix=nx+i
              if(pref(ip).lt.0.0) then
               print*,'Error in readapriori.f. A priori file '
               print*,'must be on pressure grid '
               print*,'Model 30'
               error stop 1
              endif            
              do 406 j=i+1,nlen
               jp = j-nlevel*int((float(j)-0.5)/float(nlevel))
               jl = 1 + int((float(j)-0.5)/float(nlevel))
               jx=nx+j

               delp = log(pref(jp))-log(pref(ip))
               arg = abs(delp/clen1)

               flon = (il-1)*dlong
               flon1 = (jl-1)*dlong
               dlon = flon1-flon
               if(dlon.gt.180.) dlon=dlon-360.
               if(dlon.lt.-180) dlon=dlon+360.
               arg1 = abs(dlon/clen2)

               xfac = exp(-(arg+arg1))

               if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
               endif

406           continue
405          continue               

             nx=nx+nlen


           elseif(varident(ivar,3).eq.31)then
C          ***** inhomogeneous disc model 2  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
               read(28,1)buffer
               if(buffer(1:2).eq.'Ex')then
                iex=1
                read(28,*)nlong,clen2
               else
                iex=0
                read(buffer,*)nlong,clen2
               endif
               varparam(ivar,1)=nlong
               if(iex.eq.0)then
                read(28,*)(dhsphere(1,j),j=1,nlong),err
               else
                read(28,*)(dhsphere(1,j),j=1,nlong),
     1           (eref(j,1),j=1,nlong)
               endif
               read(28,*)xpc
               varparam(ivar,2)=xpc
             close(28)
             do 401 j=1,nlong
              ix=nx+j
              xfac=dhsphere(1,j)
              if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
              else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
              endif
              if(iex.eq.0)then
               err = err/xfac
              else
               err = eref(j,1)/xfac
              endif

              sx(ix,ix) = err**2

401          continue 
 
             dlong=360.0/float(nlong)
             do 408 i=1,nlong
               ix = nx + i
               do 409 j=i+1,nlong
                jx = nx + j    
                flon = (i-1)*dlong
                flon1 = (j-1)*dlong
                dlon = flon1-flon
                if(dlon.gt.180.) dlon=dlon-360.
                if(dlon.lt.-180) dlon=dlon+360.

                arg = abs(dlon/clen2)
                xfac = exp(-arg)
                if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
                endif
                        
409            continue
408           continue


             nx=nx+nlong


           elseif (varident(ivar,3).eq.32)then
C            ******** profile held as value at a VARIABLE knee pressure
C            ******** plus a fractional scale height. Below the knee
C            ******** pressure the profile is set to drop off exponentially
C            Read in xdeep,fsh,pknee
             read(27,*)pknee,eknee
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2
             ix = nx+3
             if(pknee.gt.0)then
                x0(ix)=alog(pknee)
                lx(ix)=1
             else
                print*,'Error in readapriori - pknee must be > 0'
                error stop 1
             endif
             sx(ix,ix) = (eknee/pknee)**2

             nx = nx+3

           elseif(varident(ivar,3).eq.33)then
C          ***** inhomogeneous disc model 1  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'Model 30'
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,*)nlong,nlevel,clen1,clen2
             if(idiag.gt.0)print*,nlong,nlevel,clen1,clen2
             if(nlevel+2.gt.mparam)then
              if(idiag.gt.0)print*,'nlevel+2 > mparam',
     1         nlevel+2,mparam
              print*,'Need to reduce nlong,nlevel or increase mparam'
              error stop 1
             endif
             varparam(ivar,1)=nlong*nlevel
             varparam(ivar,2)=nlevel
             ipar=3
             ix=nx
             do 403 i=1,nlevel
              read(28,*)pref(i),(dhsphere(i,j),j=1,nlong),
     1         eref(1,i)
              varparam(ivar,ipar)=pref(i)
              ipar=ipar+1
              do 404 j=1,nlong
               ix=nx + (j-1)*nlevel+i
C              For vmrs and cloud density always hold the log. 
C              Avoids instabilities arising from greatly different profiles 
C              such as T and vmrs
               if(varident(ivar,1).eq.0)then
C               *** temperature, leave alone ****
                x0(ix) = dhsphere(i,j)
                err = eref(1,i)
               else
C               **** vmr, cloud, para-H2 , fcloud, take logs ***
                if(dhsphere(i,j).gt.0.0) then
                  x0(ix) = alog(dhsphere(i,j)) 
                  lx(ix)=1
                else 
                  print*,'Error in readapriori.f. Cant take log of zero'
                  print*,i,dhsphere(i,j)
                  error stop 1
                endif
                err = eref(1,i)/dhsphere(i,j)
               endif
               sx(ix,ix)=err**2
404           continue
403          continue

             read(28,*)(hfrac(j),j=1,nlong),efrac

             nlen = nlong*nlevel
             do 705 j=1,nlong
              ix=nx+nlen+j
              x0(ix)=hfrac(j)
              sx(ix,ix)=efrac**2
705          continue

             dlong = 360.0/float(nlong)
             do 706 i=1,nlen
              ip = i-nlevel*int((float(i)-0.5)/float(nlevel))
              il = 1 + int((float(i)-0.5)/float(nlevel))
              ix=nx+i
              if(pref(ip).lt.0.0) then
               print*,'Error in readapriori.f. A priori file '
               print*,'must be on pressure grid '
               print*,'Model 30'
               error stop 1
              endif            
              do 707 j=i+1,nlen
               jp = j-nlevel*int((float(j)-0.5)/float(nlevel))
               jl = 1 + int((float(j)-0.5)/float(nlevel))
               jx=nx+j

               delp = log(pref(jp))-log(pref(ip))
               arg = abs(delp/clen1)

               flon = (il-1)*dlong
               flon1 = (jl-1)*dlong
               dlon = flon1-flon
               if(dlon.gt.180.) dlon=dlon-360.
               if(dlon.lt.-180) dlon=dlon+360.
               arg1 = abs(dlon/clen2)

               xfac = exp(-(arg+arg1))
               if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
               endif

707           continue
706          continue               

             do 807 i=1,nlong
              ix=nx+nlen+i
              do 906 j=i+1,nlong
               jx=nx+nlen+j
               flon = (i-1)*dlong
               flon1 = (j-1)*dlong
               dlon = flon1-flon
               if(dlon.gt.180.) dlon=dlon-360.
               if(dlon.lt.-180) dlon=dlon+360.
               arg1 = abs(dlon/clen2)
               xfac = exp(-arg1)

               if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
               endif

906           continue
807          continue

             nx=nx+nlen+nlong


           elseif(varident(ivar,3).eq.34)then
C            **** Milne-Eddington temperature profile *******
C            Read in bolometric temperature
             ix = nx+1
             read(27,*)xfac,err
             x0(ix)=xfac
             sx(ix,ix) = err**2
             lx(ix)=0
C            Read in pressure-scaling factor
             ix=ix+1
             read(27,*)xfac,err
             if(xfac.gt.0)then
              x0(ix)=alog(xfac)
              err = err/xfac
              sx(ix,ix) = err**2
              lx(ix)=1         
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             read(27,*)xlapse
             varparam(ivar,1)=xlapse

             nx = nx+2


           elseif(varident(ivar,3).eq.35)then
C          ***** axisymmetric model continuous  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'Model 35'
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,1)buffer
             if(buffer(1:2).eq.'Ex')then
              iex=1
              read(28,*)nlat,nlevel,clen1,clen2
             else
              iex=0
              read(buffer,*)nlat,nlevel,clen1,clen2
             endif
             if(idiag.gt.0)print*,'iex = ',iex
             if(idiag.gt.0)print*,nlat,nlevel,clen1,clen2
             if(nlevel+2.gt.mparam)then
              print*,'nlevel+2 > mparam',
     1         nlevel+2,mparam
              print*,'Need to reduce nlong,nlevel or increase mparam'
              error stop 1
             endif
             varparam(ivar,1)=nlat*nlevel
             varparam(ivar,2)=nlevel
             ipar=3
             ix=nx
             do 363 i=1,nlevel
              if(iex.eq.0)then
               read(28,*)pref(i),(dhsphere(i,j),j=1,nlat),
     1         eref(1,i)
              else
               read(28,*)pref(i),(dhsphere(i,j),j=1,nlat),
     1         (eref(j,i),j=1,nlat)
              endif
              varparam(ivar,ipar)=pref(i)
              ipar=ipar+1
              do 364 j=1,nlat
               ix=nx + (j-1)*nlevel+i
C              For vmrs and cloud density always hold the log. 
C              Avoids instabilities arising from greatly different profiles 
C              such as T and vmrs
               if(varident(ivar,1).eq.0)then
C               *** temperature, leave alone ****
                x0(ix) = dhsphere(i,j)
                if(iex.eq.0)then
                 err = eref(1,i)
                else
                 err = eref(j,i)
                endif
               else
C               **** vmr, cloud, para-H2 , fcloud, take logs ***
                if(dhsphere(i,j).gt.0.0) then
                  x0(ix) = alog(dhsphere(i,j)) 
                  lx(ix)=1
                else 
                  print*,'Error in readapriori.f. Cant take log of zero'
                  print*,i,dhsphere(i,j)
                  error stop 1
                endif
                if(iex.eq.0)then
                 err = eref(1,i)/dhsphere(i,j)
                else
                 err = eref(j,i)/dhsphere(i,j)
                endif
               endif
               sx(ix,ix)=err**2
364           continue
363          continue
             close(28)

             nlen = nlat*nlevel
             dlat = 180.0/float(nlat-1)
             do 465 i=1,nlen
              ip = i-nlevel*int((float(i)-0.5)/float(nlevel))
              il = 1 + int((float(i)-0.5)/float(nlevel))
              ix=nx+i
              if(pref(ip).lt.0.0) then
               print*,'Error in readapriori.f. A priori file '
               print*,'must be on pressure grid '
               print*,'Model 35'
               error stop 1
              endif            
              do 466 j=i+1,nlen
               jp = j-nlevel*int((float(j)-0.5)/float(nlevel))
               jl = 1 + int((float(j)-0.5)/float(nlevel))
               jx=nx+j

               delp = log(pref(jp))-log(pref(ip))
               arg = abs(delp/clen1)

               flat = -90+(il-1)*dlat
               flat1 = -90+(jl-1)*dlat
               dlat = flat1-flat
               arg1 = abs(dlat/clen2)

               xfac = exp(-(arg+arg1))
               if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
               endif

466           continue
465          continue               

             nx=nx+nlen


           elseif(varident(ivar,3).eq.36)then
C          ***** axisymmetric model continuous  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
               read(28,1)buffer
               if(buffer(1:2).eq.'Ex')then
                iex=1
                read(28,*)nlong,clen2
               else
                iex=0
                read(buffer,*)nlat,clen2
               endif
               varparam(ivar,1)=nlat
               if(iex.eq.0)then
                read(28,*)(dhsphere(1,j),j=1,nlat),err
               else
                read(28,*)(dhsphere(1,j),j=1,nlat),
     1           (eref(j,1),j=1,nlat)
               endif
             close(28)
             do 461 j=1,nlat
              ix=nx+j
              xfac=dhsphere(1,j)
              if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
              else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
              endif
              if(iex.eq.0)then
               err = err/xfac
              else
               err = eref(j,1)/xfac
              endif

              sx(ix,ix) = err**2

461          continue 
 
             dlat=180.0/float(nlat-1)
             do 468 i=1,nlat
               ix = nx + i
               do 469 j=i+1,nlat
                jx = nx + j    
                flat = -90+(i-1)*dlong
                flat1 = -90+(j-1)*dlong
                dlat = flat1-flat

                arg = abs(dlat/clen2)
                xfac = exp(-arg)
                if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
                endif
                        
469            continue
468           continue


             nx=nx+nlat

           elseif (varident(ivar,3).eq.37)then
C          ***** specified opacity per bar between two pressure  ********
C           Read in pressures
             read(27,*)press1,press2
             if(press2.gt.press1)then
              print*,'Error in readapriori.f for model 37'
              print*,'p2 should be less than p1'
              error stop 1
             endif
             varparam(ivar,1)=press1
             varparam(ivar,2)=press2
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

             nx = nx+1

           elseif(varident(ivar,3).eq.38)then
C          ***** karkoschka neptune methane profile  ********
C            Read in slope parameter
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            Read in slope parameters xdeep, xstrat,RH
             read(27,*)xc1,xc2,xrh

             varparam(ivar,1)=xc1
             varparam(ivar,2)=xc2
             varparam(ivar,3)=xrh

             nx = nx+1

           elseif(varident(ivar,3).eq.39)then
C          ***** irwin neptune methane profile  ********
C            Read in deep ch4 vmr
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            Read in parameters xstrat,RH
             read(27,*)xc2,xrh

             varparam(ivar,1)=xc2
             varparam(ivar,2)=xrh
             nx = nx+1

           elseif(varident(ivar,3).eq.40)then
C          ***** toledo photochemical haze profile  ********
C            Read in total base specific density (particles/g)
             ix = nx+1
             read(27,*)xcol,err
             if(xcol.gt.0.0)then
               x0(ix)=alog(xcol)
               lx(ix)=1
             else
               print*,'Error in readpriori - xcol must be > 0'
               error stop 1
             endif
             err = err/xcol
             sx(ix,ix) = err**2

C            Read in fractional scale height
             ix = nx+2
             read(27,*)xfsh,efsh
             if(xfsh.gt.0.0)then
               x0(ix)=alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfsh must be > 0'
               error stop 1
             endif
             err = efsh/xfsh
             sx(ix,ix) = err**2


C            Read in parameters p1,p2,p3
             read(27,*)p1,p2,p3

             varparam(ivar,1)=p1
             varparam(ivar,2)=p2
             varparam(ivar,3)=p3
             nx = nx+2

           elseif(varident(ivar,3).eq.41)then
C          ***** sromovsky descended methane profile  ********
C            Read in deep ch4 vmr
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori:41:1 - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            read in deep pressure
             ix=ix+1
             read(27,*)p1,err
             if(p1.gt.0.0)then
               x0(ix)=alog(p1)
               lx(ix)=1
             else
               print*,'Error in readpriori:41:2 - p1 must be > 0'
               error stop 1
             endif
             err = err/p1
             sx(ix,ix) = err**2

C            read in cloud top RH (0-1)
             ix=ix+1
             read(27,*)p1,err
             if(p1.gt.0.0)then
               x0(ix)=alog(p1)
               lx(ix)=1
             else
               print*,'Error in readpriori:41:3 - rhc must be > 0'
               error stop 1
             endif
             err = err/p1  
             sx(ix,ix) = err**2

C            read in tropopause RH (0-1)
             ix=ix+1
             read(27,*)p1,err
             if(p1.gt.0.0)then
               x0(ix)=alog(p1)
               lx(ix)=1
             else
               print*,'Error in readpriori:41:4 - rhm must be > 0'
               error stop 1
             endif
             err = err/p1  
             sx(ix,ix) = err**2

C            read in descended vx parameter
             ix=ix+1
             read(27,*)p1,err
             if(p1.gt.0.0)then
               x0(ix)=alog(p1)
               lx(ix)=1
             else
               print*,'Error in readpriori:41:5 -vx must be > 0'
               error stop 1
             endif
             err = err/p1  
             sx(ix,ix) = err**2

        
C            Read in parameters: xstrat and tropopause pressure
             read(27,*)xc2,xrh

             varparam(ivar,1)=xc2
             varparam(ivar,2)=xrh

             nx = nx+5

           elseif(varident(ivar,3).eq.42)then
C          ***** Ackerman and Marley vmr/cloud model  ********
C            Read in deep vmr
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori:42:1 - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            Read in upwards flux
             ix = nx+2
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori:42:2 - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            read in f_rain
             ix=nx+3
             read(27,*)p1,err
             if(p1.gt.0.0)then
               x0(ix)=alog(p1)
               lx(ix)=1
             else
               print*,'Error in readpriori:42:3 - f_rain must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

C            Read in parameters: imodel, jcont, denscond, radcond, mwcond, x-section
             read(27,*)xc2,xrh,clen1,clen2,xfac,err

             varparam(ivar,1)=xc2
             varparam(ivar,2)=xrh
             varparam(ivar,3)=clen1
             varparam(ivar,4)=clen2
             varparam(ivar,5)=xfac
             varparam(ivar,6)=err

             nx=nx+3

           elseif(varident(ivar,3).eq.43)then
C          ***** Parmentier and Guillot (2014) and Line et al. (2013)
C        double grey analytic TP profile  ********
             do i=1,5
              ix = nx+i
              read(27,*)xfac,err
              if(xfac.gt.0.0)then
                x0(ix)=alog(xfac)
                lx(ix)=1
              else
                print*,'Error in readpriori:43 - xfac must be > 0'
                error stop 1
              endif
              err = err/xfac
              sx(ix,ix) = err**2
             enddo

C            Read in parameters: Tstar, Rstar, Sdist, Tint
             read(27,*)xc2,xrh,clen1,clen2

             varparam(ivar,1)=xc2
             varparam(ivar,2)=xrh
             varparam(ivar,3)=clen1
             varparam(ivar,4)=clen2

             nx = nx+5

           elseif(varident(ivar,3).eq.44)then
C          ***** inhomogeneous disc model with Line et al. (2013)
C          ***** and  Parmentier and Guillot (2014) double grey analytic 
C          ***** TP profile  ********
             read(27,1)ipfile
             if(idiag.gt.0)then
              print*,'Model 44'
              print*,'reading variable ',ivar,' from ',ipfile
             endif
             open(28,file=ipfile,status='old')
             read(28,1)buffer
             if(buffer(1:2).eq.'Ex')then
              iex=1
              read(28,*)nlong,clen2
             else
              iex=0
              read(buffer,*)nlong,clen2
             endif
             if(idiag.gt.0)print*,'iex = ',iex
             if(idiag.gt.0)print*,nlong,clen2
             varparam(ivar,1)=nlong
             ix=nx
             do 803 i=1,5
              if(iex.eq.0)then
               read(28,*)(dhsphere(i,j),j=1,nlong),
     1         eref(1,i)
              else
               read(28,*)(dhsphere(i,j),j=1,nlong),
     1         (eref(j,i),j=1,nlong)
              endif
              do 804 j=1,nlong
               ix=nx + (j-1)*5+i
               if(dhsphere(i,j).gt.0.0) then
                  x0(ix) = alog(dhsphere(i,j)) 
                  lx(ix)=1
               else 
                  print*,'Error in readapriori.f. Cant take log of zero'
                  print*,i,dhsphere(i,j)
                  error stop 1
               endif
               if(iex.eq.0)then
                 err = eref(1,i)/dhsphere(i,j)
               else
                 err = eref(j,i)/dhsphere(i,j)
               endif
               sx(ix,ix)=err**2
804           continue
803          continue
             read(28,*)xpc
             varparam(ivar,2)=xpc
             read(28,*)(varparam(ivar,j),j=3,6)
             close(28)

             nlen = nlong*5
             dlong = 360.0/float(nlong)
             do 805 i=1,nlen
              il = 1 + int((float(i)-0.5)/5.0)
              ix=nx+i
              do 806 j=i+1,nlen
               jl = 1 + int((float(j)-0.5)/5.0)
               jx=nx+j

               flon = (il-1)*dlong
               flon1 = (jl-1)*dlong
               dlon = flon1-flon
               if(dlon.gt.180.) dlon=dlon-360.
               if(dlon.lt.-180) dlon=dlon+360.
               arg1 = abs(dlon/clen2)

               xfac = exp(-arg1)

               if(xfac.ge.SXMINFAC)then  
                 sx(ix,jx) = sqrt(sx(ix,ix)*sx(jx,jx))*xfac
                 sx(jx,ix) = sx(ix,jx)
               endif

806           continue
805          continue               

             nx=nx+nlen

           elseif(varident(ivar,3).eq.45)then
C          ***** irwin neptune methane profile, but all variable  ********
C            Read in deep ch4 vmr
             ix = nx+1
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2
C            Read in intermediate relative humidity
             ix = nx+2
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2
C            Read in stratosphheric ch4 vmr
             ix = nx+3
             read(27,*)xfac,err
             if(xfac.gt.0.0)then
               x0(ix)=alog(xfac)
               lx(ix)=1
             else
               print*,'Error in readpriori - xfac must be > 0'
               error stop 1
             endif
             err = err/xfac
             sx(ix,ix) = err**2

             nx = nx+3

           elseif (varident(ivar,3).eq.46)then
C            ** profile held as twin peak OD, altitude and FWHM (km) (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)hknee,eknee
             read(27,*)xwid,ewid

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2


C            Read in xdeep, pknee, xwid for 2nd component

             read(27,*)xdeep,edeep
             read(27,*)hknee,eknee
             read(27,*)xwid,ewid

             ix = nx+4
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+5
             x0(ix) = hknee
             sx(ix,ix) = eknee**2

             ix = nx+6
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+6


           elseif (varident(ivar,3).eq.47)then
C            ** profile held as integrated OD, peak pressure and FWHM (log P) (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.48)then
C            ******** profile held as value at a VARIABLE base pressure,
C            ******** VARIABLE top pressure,
C            ******** plus a fractional scale height. Below the base
C            ******** pressure and above the top the profile is set to 
C            drop off exponentially
C            Read in xdeep,fsh,pknee
             read(27,*)pknee,eknee
             read(27,*)ptop,etop
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2

             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             ix = nx+3
             if(pknee.gt.0)then
                x0(ix)=alog(pknee)
                lx(ix)=1
             else
                print*,'Error in readapriori - pknee must be > 0'
                error stop 1
             endif
             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+4
             if(ptop.gt.0)then
                x0(ix)=alog(ptop)
                lx(ix)=1
             else
                print*,'Error in readapriori - ptop must be > 0'
                error stop 1
             endif
             sx(ix,ix) = (etop/ptop)**2

             nx = nx+4


           elseif (varident(ivar,3).eq.49)then
C            * profile is a multiple of the gas profile of
C            *another gas. Used for things like CH4 isotopologues
C            * where, for example CH3D is a fixed factor of the CH4
C            * profile, which is a variable and varies with height.
C            * Also works for cloud profiles if ID < 0.
C            Read in ID,ISO of gas profile to multiply.
             read(27,*)k1,k2
             read(27,*)xdeep,edeep
             ix = nx+1
             x0(ix)=alog(xdeep)
             lx(ix)=1
             err = edeep/xdeep
             sx(ix,ix)=err**2
             varparam(ivar,1)=k1
             varparam(ivar,2)=k2

             nx=nx+1

           elseif (varident(ivar,3).eq.50)then
C            ** profile held as peak OD, pressure and FWHM (log P) (Lorentzian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.51)then
C            ** profile held as integrated OD, top pressure, width (logp) and FWHM (log P) (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)ywid,eywid
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(ywid)
             lx(ix)=1

             sx(ix,ix) = (eywid/ywid)**2

             ix = nx+4
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.52)then
C            ** profile held as integrated OD, peak pressure and FWHM (log P) (Gaussian) **
C            ** but with different gaussian below peak and also a fixed cut at lower
C            ** pressures (based on model 47). Built for Jupiter to differentiate between
C            ** main haze and overlying haze at ~0.2 atm
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid
             read(27,*)xwid1,ewid1
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             
             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             ix = nx+4
             x0(ix) = alog(xwid1)
             lx(ix)=1

             sx(ix,ix) = (ewid1/xwid1)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.53)then
C            ******** profile held as a value at a certain pressure and 
C            ******** fractional scale height 
C            Read in xknee,fsh,pknee
             read(27,*)pknee
             read(27,*)xknee,eknee
             read(27,*)xfsh,efsh
             read(27,*)xdeep,edeep
             varparam(ivar,1) = pknee
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xknee
              err = eknee
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xknee.gt.0)then
                x0(ix)=alog(xknee)
                lx(ix)=1
              else
                print*,'Error in readapriori - xknee must be > 0'
                error stop 1
              endif
              err = eknee/xknee
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2
             ix = nx+3
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xdeep
              err = edeep
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xdeep.gt.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori - xdeep must be > 0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2

             nx = nx+3

           elseif (varident(ivar,3).eq.54)then
C            ** profile held as integrated OD, peak pressure and FWHM (log P) **
C            ** but with gaussian shape below peak and exponential shape above.
C            ** Designed to mimic the main Galileo Probe Nephelometer cloud.

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xwid,ewid
             read(27,*)xwid1,ewid1
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             
             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             ix = nx+4
             x0(ix) = alog(xwid1)
             lx(ix)=1

             sx(ix,ix) = (ewid1/xwid1)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.55)then
C            ******** profile held as a value at a certain pressure and 
C            ******** fractional scale height, limited to remain in retrievable given range

             read(27,*)pknee
             read(27,*)xknee,eknee
             read(27,*)xfsh,efsh
             read(27,*)xlim1,elim1
             read(27,*)xlim2,elim2
             varparam(ivar,1) = pknee

             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
              x0(ix)=xknee
              err = eknee
             else
C             *** vmr, fcloud, para-H2 or cloud, take logs *********
              if(xknee.gt.0)then
                x0(ix)=alog(xknee)
                lx(ix)=1
              else
                print*,'Error in readapriori - xknee must be > 0'
                error stop 1
              endif
              err = eknee/xknee
             endif
             sx(ix,ix)=err**2

             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             ix = nx+3
             if(xlim1.gt.0.0)then
               x0(ix) = alog(xlim1)
               lx(ix)=1
             else
               print*,'Error in readapriori - xlim1 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (elim1/xlim1)**2

             ix = nx+4
             if(xlim2.gt.0.0)then
               x0(ix) = alog(xlim2)
               lx(ix)=1
             else
               print*,'Error in readapriori - xlim2 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (elim2/xlim2)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.56)then
C            Variable deep abundance, middle abundance, max relative humidity and knee pressure
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)xrh,erh
             read(27,*)pknee, icond

             varparam(ivar,1)=pknee
             varparam(ivar,2)=icond

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             nx=nx+3

           elseif (varident(ivar,3).eq.57)then
C            ******** profile held as deep amount, upper amount, knee pressure and upper pressure  ** 
C            Read in xdeep,fsh,pknee,pstrat
             read(27,*)pknee,pstrat
             read(27,*)xdeep,edeep
             read(27,*)xfsh,efsh
             varparam(ivar,1) = pknee
             varparam(ivar,2) = pstrat
             ix = nx+1
             if(varident(ivar,1).eq.0)then
C             *** temperature, leave alone ********
C              x0(ix)=xdeep
C              err = edeep
             else
C             *** vmr, para-H2 or cloud, take logs *********
              if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
             endif
             sx(ix,ix)=err**2
             ix = nx+2
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
	       lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+2

           elseif (varident(ivar,3).eq.58)then
C            ******** profile held as value at a VARIABLE knee pressure
C            ******** plus a fractional scale height. Below the knee
C            ******** pressure the profile is set to drop off exponentially
C            Like model 32, but parameter order swapped and model assumed xdeep means
C            Integrated opacity, not the specific density at pknee
C            Read in xdeep,fsh,pknee

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)xfsh,efsh


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(xfsh)
             lx(ix)=1

             sx(ix,ix) = (efsh/xfsh)**2

             nx = nx+3

           elseif (varident(ivar,3).eq.59)then
C            Variable deep abundance, middle abundance above knee, 
C            fractional scale height in middle region, max relative humidity 
C            and knee pressure
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)xfsh,efsh
             read(27,*)xrh,erh
             read(27,*)pknee

             varparam(ivar,1)=pknee

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(xmid.gt.0.0)then
                x0(ix)=alog(xfsh)
                lx(ix)=1
             else
               print*,'Error in readapriori. xfsh must be > 0.0'
               error stop 1
             endif
             err = efsh/xfsh
             sx(ix,ix)=err**2

             ix = nx+4
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             nx=nx+4

           elseif (varident(ivar,3).eq.60)then
C            ** profile held as max specific density, top pressure, width (logp) and FWHM (log P) (Gaussian) **
C            Read in xdeep, pknee, xwid

             read(27,*)xdeep,edeep
             read(27,*)pknee,eknee
             read(27,*)ywid,eywid
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(pknee)
             lx(ix)=1

             sx(ix,ix) = (eknee/pknee)**2

             ix = nx+3
             x0(ix) = alog(ywid)
             lx(ix)=1

             sx(ix,ix) = (eywid/ywid)**2

             ix = nx+4
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+4

           elseif (varident(ivar,3).eq.61)then
C            ** profile held specific density at a cloud top pressure, the fractional
C            scale height below that and bottom pressure, with a gaussian tail-off above and below

             read(27,*)xdeep,edeep
             read(27,*)ptop,etop
             read(27,*)pbot,ebot
             read(27,*)xfsh,efsh
             read(27,*)xwid,ewid


             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif


             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             x0(ix) = alog(ptop)
             lx(ix)=1

             sx(ix,ix) = (etop/ptop)**2

             ix = nx+3
             x0(ix) = alog(pbot)
             lx(ix)=1

             sx(ix,ix) = (ebot/pbot)**2
 
             ix=nx+4

             x0(ix) = alog(xfsh)
             lx(ix)=1

             sx(ix,ix) = (efsh/xfsh)**2

             ix = nx+5
             x0(ix) = alog(xwid)
             lx(ix)=1

             sx(ix,ix) = (ewid/xwid)**2

             nx = nx+5

           elseif (varident(ivar,3).eq.62)then
C            Variable deep abundance, middle abundance, max relative humidity,
C            relative humidity rate of decrease
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)pknee

             varparam(ivar,1)=pknee

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+4
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (exscale/xscale)**2

             nx=nx+4

           elseif (varident(ivar,3).eq.63)then
C            Variable deep abundance, middle abundance, max relative humidity,
C            relative humidity rate of decrease, cloud opacity, cloud fsd,
C            pknee and associated cloud ID, phaze, whaze
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)xcdeep,ecdeep
             read(27,*)xfsh,efsh
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             read(27,*)varparam(ivar,3),varparam(ivar,4)

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+4
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (exscale/xscale)**2

             ix = nx+5
             if(xcdeep.gt.0.0)then
               x0(ix) = alog(xcdeep)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecdeep/xcdeep)**2

             ix = nx+6
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx=nx+6

           elseif (varident(ivar,3).eq.64)then
C            Variable deep abundance, middle abundance, fsh above pknee, max relative humidity,
C            relative humidity rate of decrease, cloud opacity, cloud fsd,
C            pknee and associated cloud ID, phaze, whaze
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)yfsh,eyfsh
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)xcdeep,ecdeep
             read(27,*)xfsh,efsh
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             read(27,*)varparam(ivar,3),varparam(ivar,4)

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(yfsh.gt.0.0)then
                x0(ix)=alog(yfsh)
                lx(ix)=1
             else
               print*,'Error in readapriori. yfsh must be > 0.0'
               error stop 1
             endif
             err = eyfsh/yfsh
             sx(ix,ix)=err**2

             ix = nx+4
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+5
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (exscale/xscale)**2

             ix = nx+6
             if(xcdeep.gt.0.0)then
               x0(ix) = alog(xcdeep)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecdeep/xcdeep)**2

             ix = nx+7
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             nx=nx+7


           elseif (varident(ivar,3).eq.65)then
C            Variable deep abundance, middle abundance, fsh above pknee, max relative humidity,
C            relative humidity rate of decrease, cloud opacity, cloud fsd,
C            pknee and associated cloud ID, phaze, whaze
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)yfsh,eyfsh
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)xcdeep,ecdeep
             read(27,*)xfsh,efsh
             read(27,*)xbase,ebase
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             read(27,*)varparam(ivar,3),varparam(ivar,4)

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(yfsh.gt.0.0)then
                x0(ix)=alog(yfsh)
                lx(ix)=1
             else
               print*,'Error in readapriori. yfsh must be > 0.0'
               error stop 1
             endif
             err = eyfsh/yfsh
             sx(ix,ix)=err**2

             ix = nx+4
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+5
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (exscale/xscale)**2

             ix = nx+6
             if(xcdeep.gt.0.0)then
               x0(ix) = alog(xcdeep)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecdeep/xcdeep)**2

             ix = nx+7
             if(xfsh.gt.0.0)then
               x0(ix) = alog(xfsh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh/xfsh)**2

             ix = nx+8
             if(xbase.gt.0.0)then
               x0(ix) = alog(xbase)
               lx(ix)=1
             else
               print*,'Error in readapriori - xbase must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ebase/xbase)**2

             nx=nx+8

           elseif (varident(ivar,3).eq.66)then
C            Jovian NH3/cloud model. Input variables are:
C            NH3 deep abundance, middle abundance, fsh above pknee, max relative humidity, RH rate of decrease, 
C            cloud opacity1, cloud fsh1, pknee,
C            cloud opacity2, cloud fsh2,
C            associated cloud IDs, 
C            phaze1, whaze1.
C            phaze2, whaze2.
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)yfsh,eyfsh
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)xcdeep1,ecdeep1
             read(27,*)xfsh1,efsh1
             read(27,*)xpknee,epknee
             read(27,*)xcdeep2,ecdeep2
             read(27,*)xfsh2,efsh2
             read(27,*)varparam(ivar,1),varparam(ivar,2)
             read(27,*)varparam(ivar,3),varparam(ivar,4)
             read(27,*)varparam(ivar,5),varparam(ivar,6)

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               error stop 1
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               error stop 1
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(yfsh.gt.0.0)then
                x0(ix)=alog(yfsh)
                lx(ix)=1
             else
               print*,'Error in readapriori. yfsh must be > 0.0'
               error stop 1
             endif
             err = eyfsh/yfsh
             sx(ix,ix)=err**2

             ix = nx+4
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+5
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (exscale/xscale)**2

             ix = nx+6
             if(xcdeep1.gt.0.0)then
               x0(ix) = alog(xcdeep1)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep1 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecdeep1/xcdeep1)**2

             ix = nx+7
             if(xfsh1.gt.0.0)then
               x0(ix) = alog(xfsh1)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh1 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh1/xfsh1)**2

             ix = nx+8
             if(xpknee.gt.0.0)then
               x0(ix) = alog(xpknee)
               lx(ix)=1
             else
               print*,'Error in readapriori - xpknee must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (epknee/xpknee)**2

             ix = nx+9
             if(xcdeep2.gt.0.0)then
               x0(ix) = alog(xcdeep2)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep2 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (ecdeep2/xcdeep2)**2

             ix = nx+10
             if(xfsh2.gt.0.0)then
               x0(ix) = alog(xfsh2)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh2 must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (efsh2/xfsh2)**2


             nx=nx+10

           elseif (varident(ivar,3).eq.67)then
C            Saturn NH3/cloud model. Input variables are:
C            NH3 deep abundance, middle abundance, fsh above pknee, max relative humidity, RH rate of decrease, 
C            cloud opacity1, cloud fsh1, pknee,
C            cloud opacity2, cloud fsh2, ptop
C            rate of cut-off above/below upper cloud
C            associated cloud IDs, 
             read(27,*)xdeep,edeep
             read(27,*)xmid,emid
             read(27,*)yfsh,eyfsh
             read(27,*)xrh,erh
             read(27,*)xscale,exscale
             read(27,*)xcdeep1,ecdeep1
             read(27,*)xfsh1,efsh1
             read(27,*)xpknee,epknee
             read(27,*)xcdeep2,ecdeep2
             read(27,*)xfsh2,efsh2
             read(27,*)xptop,eptop
             read(27,*)varparam(ivar,1)
             read(27,*)varparam(ivar,2),varparam(ivar,3)

             ix = nx+1
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori. xdeep must be > 0.0'
               stop
             endif
             err = edeep/xdeep
             sx(ix,ix)=err**2

             ix = nx+2
             if(xmid.gt.0.0)then
                x0(ix)=alog(xmid)
                lx(ix)=1
             else
               print*,'Error in readapriori. xmid must be > 0.0'
               stop
             endif
             err = emid/xmid
             sx(ix,ix)=err**2

             ix = nx+3
             if(yfsh.gt.0.0)then
                x0(ix)=alog(yfsh)
                lx(ix)=1
             else
               print*,'Error in readapriori. yfsh must be > 0.0'
               stop
             endif
             err = eyfsh/yfsh
             sx(ix,ix)=err**2

             ix = nx+4
             if(xrh.gt.0.0)then
               x0(ix) = alog(xrh)
               lx(ix)=1
             else
               print*,'Error in readapriori - xrh must be > 0'
               stop
             endif
             sx(ix,ix) = (erh/xrh)**2

             ix = nx+5
             if(xscale.gt.0.0)then
               x0(ix) = alog(xscale)
               lx(ix)=1
             else
               print*,'Error in readapriori - xscale must be > 0'
               stop
             endif
             sx(ix,ix) = (exscale/xscale)**2

             ix = nx+6
             if(xcdeep1.gt.0.0)then
               x0(ix) = alog(xcdeep1)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep1 must be > 0'
               stop
             endif
             sx(ix,ix) = (ecdeep1/xcdeep1)**2

             ix = nx+7
             if(xfsh1.gt.0.0)then
               x0(ix) = alog(xfsh1)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh1 must be > 0'
               stop
             endif
             sx(ix,ix) = (efsh1/xfsh1)**2

             ix = nx+8
             if(xpknee.gt.0.0)then
               x0(ix) = alog(xpknee)
               lx(ix)=1
             else
               print*,'Error in readapriori - xpknee must be > 0'
               stop
             endif
             sx(ix,ix) = (epknee/xpknee)**2

             ix = nx+9
             if(xcdeep2.gt.0.0)then
               x0(ix) = alog(xcdeep2)
               lx(ix)=1
             else
               print*,'Error in readapriori - xcdeep2 must be > 0'
               stop
             endif
             sx(ix,ix) = (ecdeep2/xcdeep2)**2

             ix = nx+10
             if(xfsh2.gt.0.0)then
               x0(ix) = alog(xfsh2)
               lx(ix)=1
             else
               print*,'Error in readapriori - xfsh2 must be > 0'
               stop
             endif
             sx(ix,ix) = (efsh2/xfsh2)**2

             ix = nx+11
             if(xptop.gt.0.0)then
               x0(ix) = alog(xptop)
               lx(ix)=1
             else
               print*,'Error in readapriori - xptop must be > 0'
               stop
             endif
             sx(ix,ix) = (eptop/xptop)**2


             nx=nx+11


           else         

            print*,'vartype profile parametrisation not recognised'
            print*,'ivar, varident(ivar,*)'
            print*,ivar,(varident(ivar,i),i=1,3)
            error stop 1
           endif


         else

C          Non-atmospheric and other parameters

C          extra line to force varident(ivar,3)=varident(ivar,1)
           varident(ivar,3)=varident(ivar,1)

           if(varident(ivar,1).eq.999)then
C           **** Surface temperature *******
C           Read in surface temperature and error
            ix = nx+1
            read(27,*)x0(ix),err
            sx(ix,ix) = err**2
            jsurf = ix

            nx = nx+1

           elseif(varident(ivar,1).eq.888)then
C           **** Surface albedo spectrum *******
C           Read in number of points
            read(27,*)np,clen
            varparam(ivar,1)=np
            jalb = nx+1
            do i=1,np             
             ix = jalb+i-1
             read(27,*)valb,alb,err
             if(alb.gt.0.0)then
               x0(ix)=alog(alb)
               lx(ix)=1
             else
               print*,'Error in readapriori - alb must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (err/alb)**2
             if(idiag.gt.0)print*,ix,err,alb,x0(ix),sx(ix,ix)
            enddo

            do i=1,np
             do j=1,np
               delv = vi(i)-vi(j)
               arg = abs(delv/clen)
               xfac = exp(-arg)
               if(xfac.ge.SXMINFAC)then  
                sx(nx+2+i,nx+2+j)=
     & sqrt(sx(nx+2+i,nx+2+i)*sx(nx+2+j,nx+2+j))*xfac
                sx(nx+2+j,nx+2+i)=sx(nx+2+i,nx+2+j)
               endif
             enddo
            enddo

            nx = nx+np


           elseif(varident(ivar,1).eq.889)then
C           **** Surface albedo scaling value *******
            jalb = nx+1
            ix = jalb
            read(27,*)alb,err
            if(alb.gt.0.0)then
               x0(ix)=alog(alb)
               lx(ix)=1
            else
               print*,'Error in readapriori - alb must be > 0'
               error stop 1
            endif
            sx(ix,ix) = (err/alb)**2
            if(idiag.gt.0)print*,ix,err,alb,x0(ix),sx(ix,ix)

            nx = nx+1

           elseif(varident(ivar,1).eq.887)then
C           **** Cloud x-section spectrum *******
C           Read in number of points, cloud id, and correlation between elements.
            read(27,*)np, icloud, clen
            varparam(ivar,1)=np
            varparam(ivar,2)=icloud
            jxsc = nx+1
            do i=1,np             
             ix = jxsc+i-1
             read(27,*)vi(i),xsc,err
             if(xsc.gt.0.0)then
               x0(ix)=alog(xsc)
               lx(ix)=1
             else
               print*,'Error in readapriori - xsc must be > 0'
               error stop 1
             endif
             sx(ix,ix) = (err/xsc)**2
             if(idiag.gt.0)print*,ix,err,xsc,x0(ix),sx(ix,ix)
            enddo

C           Check the wavelengths are consistent with the .rxs file
            call file(runname,xscfil,'rxs')
            open(28,file=xscfil,status='old')
54          read(28,1)buffer
            if(buffer(1:1).eq.'#')goto 54
            read(buffer,*)ncont1
            j=0
105         j=j+1
            read(28,*,end=106)vtmp(j),(xt(i),i=1,ncont1)
            read(28,*,end=106)(xt(i),i=1,ncont1)
            xy=abs(vi(j)-vtmp(j))
            if(xy.gt.0.01) then 
             if(idiag.gt.0)then
             print*,'Possible problem in readapriori.f. Model 887'
             print*,'Wavelngth/wavenumb. in .rxs inconsistent with .apr'
             print*,j,vi(j),vtmp(j)
             endif
            endif
            goto 105
106         continue
            nsec=j-1
            if (nsec.ne.np)then
             print*,'Error in readapriori.f'
             print*,'Model 887: np = ',np
             print*,'nsec in .rxs file = ',nsec
             error stop 1
            endif
            close(28)

            do i=1,np
             do j=1,np
               delv = vi(i)-vi(j)
               arg = abs(delv/clen)
               xfac = exp(-arg)
               if(xfac.ge.SXMINFAC)then  
                sx(nx+2+i,nx+2+j)=
     & sqrt(sx(nx+2+i,nx+2+i)*sx(nx+2+j,nx+2+j))*xfac
                sx(nx+2+j,nx+2+i)=sx(nx+2+i,nx+2+j)
               endif
             enddo
            enddo
   
            nx = nx+np

           elseif(varident(ivar,1).eq.777)then
C           **** Tangent altitude correction *******
            ix = nx+1
            read(27,*)x0(ix),err
            sx(ix,ix) = err**2
            jtan = ix

            nx = nx+1

           elseif(varident(ivar,1).eq.666)then
C           **** Pressure at given altitude
            ix = nx+1
            read(27,*)htan
            read(27,*)pre,err
            varparam(ivar,1) = htan
            if(pre.gt.0.0)then
              x0(ix)=alog(pre)
              lx(ix)=1
            else
              print*,'Error in readapriori - pre must be > 0'
              error stop 1
            endif
            sx(ix,ix) = (err/pre)**2
            jpre = ix

            nx = nx+1

C **************** add radius variable : JM ***************
           elseif(varident(ivar,1).eq.555)then
C           **** Radius of planet *******
            ix = nx+1
            read(27,*)x0(ix),err
            sx(ix,ix) = err**2
            jrad = ix
          
            call readrefiplan(opfile,iplanet,xlat,radius)
            jradf = jrad
            radius2 = radius+x0(ix)

            if(idiag.gt.0)print*,'radius2 = ',radius2
            nx = nx+1

           elseif (varident(ivar,1).eq.444)then
C            ** Variable cloud particle size distribution and composition
             read(27,1)rifile

             open(28,file=rifile,status='old')
C              Read mean radius and error
               read(28,*)r0,er0
               ix=nx+1

               if(MCMCflag.eq.1)then
                r0 = MCMCpr
                er0 = 1.0e-7*r0
               endif

               x0(ix)=alog(r0)
               sx(ix,ix)=(er0/r0)**2
               lx(ix)=1
C              Read radius variance and error
               read(28,*)dr,edr

               if(MCMCflag.eq.1)then
                dr = MCMCpvar
                edr = 1.0e-7*dr
               endif

               ix=nx+2
               x0(ix)=alog(dr)
               sx(ix,ix)=(edr/dr)**2
               lx(ix)=1

C              Read number of wavelengths and correlation length (wavelength/
C				wavenumbers)
               read(28,*)np,clen
               varparam(ivar,1)=np


               call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Warning in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files usually match'
                print*,rifile,np
                print*,opfile,nwave
               endif

               varparam(ivar,2)=clen

C              read reference wavelength and nr at that wavelength
               read(28,*)vm,nm
               if(MCMCflag.eq.1)then
                nm = MCMCreal
               endif
               varparam(ivar,3)=vm
               varparam(ivar,4)=nm

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,5)=lambda0
               do i=1,np             
                read(28,*)vi(i),nimag,err
                if(MCMCflag.eq.1)then
                 nimag = MCMCimag(i)
                 err = 0.1*nimag
                endif
                ix=nx+2+i
                if(i.eq.1.or.clen.gt.0.0)then
                 x0(ix)=alog(nimag)
                 sx(ix,ix)=(err/nimag)**2
                 lx(ix)=1
                 vx(ix)=vi(i)
                endif
               enddo
             close(28)

             if(clen.gt.0.0)then
              do i=1,np
               do j=i+1,np
                delv = vi(i)-vi(j)
                arg = abs(delv/clen)
                xfac = exp(-arg)
C                xfac = exp(-arg*arg)
                if(xfac.ge.SXMINFAC)then  
                 sx(nx+2+i,nx+2+j)=
     &  sqrt(sx(nx+2+i,nx+2+i)*sx(nx+2+j,nx+2+j))*xfac
                 sx(nx+2+j,nx+2+i)=sx(nx+2+i,nx+2+j)
                endif
               enddo
              enddo

              nx = nx+2+np

             else

              nx = nx + 3

             endif



           elseif (varident(ivar,1).eq.447)then
C            ** Variable cloud particle size distribution and composition
             read(27,1)rifile

             open(28,file=rifile,status='old')

              ix=nx 
              do ik=1,2
C               Read mean radius and error
                read(28,*)r0,er0
                ix=ix+1

                x0(ix)=alog(r0)
                sx(ix,ix)=(er0/r0)**2
                lx(ix)=1
C               Read radius variance and error
                read(28,*)dr,edr

                ix=ix+1
                x0(ix)=alog(dr)
                sx(ix,ix)=(edr/dr)**2
                lx(ix)=1
              enddo
              read(28,*)r0,er0
              ix=ix+1
              x0(ix)=alog(r0)
               sx(ix,ix)=(er0/r0)**2
               lx(ix)=1
            
C              Read number of wavelengths and correlation length (wavelength/
C				wavenumbers)
               read(28,*)np,clen
               varparam(ivar,1)=np


               call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Warning in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files usually match'
                print*,rifile,np
                print*,opfile,nwave
               endif

               varparam(ivar,2)=clen

C              read reference wavelength and nr at that wavelength
               read(28,*)vm,nm
               if(MCMCflag.eq.1)then
                nm = MCMCreal
               endif
               varparam(ivar,3)=vm
               varparam(ivar,4)=nm

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,5)=lambda0
               do i=1,np             
                read(28,*)vi(i),nimag,err,nimag1,err1
                ix=ix+1
                if(i.eq.1.or.clen.gt.0.0)then
                 x0(ix)=alog(nimag)
                 sx(ix,ix)=(err/nimag)**2
                 lx(ix)=1
                 vx(ix)=vi(i)
                 ix=ix+1
                 x0(ix)=alog(nimag1)
                 sx(ix,ix)=(err1/nimag1)**2
                 lx(ix)=1
                 vx(ix)=vi(i)
                endif
               enddo
             close(28)

C            *** restart here with recoding. 

             if(clen.gt.0.0)then
              do i=1,np
               do j=i+1,np
                delv = vi(i)-vi(j)
                arg = abs(delv/clen)
                xfac = exp(-arg)
C                xfac = exp(-arg*arg)
                if(xfac.ge.SXMINFAC)then  
                 sx(nx+2+i,nx+2+j)=
     &  sqrt(sx(nx+2+i,nx+2+i)*sx(nx+2+j,nx+2+j))*xfac
                 sx(nx+2+j,nx+2+i)=sx(nx+2+i,nx+2+j)
                endif
               enddo
              enddo

              nx = nx+2+np

             else

              nx = nx + 3

             endif

           elseif (varident(ivar,1).eq.448)then
C            Fixed refractive index cloud
             read(27,1)rifile

             open(28,file=rifile,status='old')

               call get_xsecA(opfile,nmode,nwave,wave,xsec)

C              Read mean radius and error
               read(28,*)r0,er0
               ix=nx+1
               x0(ix)=alog(r0)
               sx(ix,ix)=(er0/r0)**2
               lx(ix)=1

C              Read radius variance and error
               read(28,*)dr,edr
               ix=nx+2
               x0(ix)=alog(dr)
               sx(ix,ix)=(edr/dr)**2
               lx(ix)=1

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,1)=lambda0

C              Read number of wavelengths 
               read(28,*)np
C               print*,'np = ',np
               do i=1,np
                 read(28,*)vi(i),nr1(i),ni1(i)
C                 print*,i,vi(i),nr1(i),ni1(i)
               enddo

             close(28)


             buffer='refindexN.dat'
             buffer(9:9)=char(ivar+48)
C             print*,buffer
             open(12,file=buffer,status='unknown')

             do i = 1,nwave
                 call verint(vi,nr1,np,yr,wave(i))
                 call verint(vi,ni1,np,yi,wave(i))
                 write(12,*)wave(i),yr,yi
C                 print*,wave(i),yr,yi
             enddo
             close(12)

             nx = nx+2


           elseif (varident(ivar,1).eq.449)then
C            Variable refractive index nimag factor
             read(27,1)rifile

             open(28,file=rifile,status='old')
C              Read mean radius and error
               read(28,*)r0,er0
               ix=nx+1
               x0(ix)=alog(r0)
               sx(ix,ix)=(er0/r0)**2
               lx(ix)=1

C              Read radius variance and error
               read(28,*)dr,edr
               ix=nx+2
               x0(ix)=alog(dr)
               sx(ix,ix)=(edr/dr)**2
               lx(ix)=1

C              Read number of wavelengths and correlation length (wavelength/
C                               wavenumbers)
               read(28,*)np
               varparam(ivar,1)=np
              call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Warning in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files usually match'
                print*,rifile,np
                print*,opfile,nwave
               endif

C              read reference wavelength and nr at that wavelength
               read(28,*)vm,nm
               varparam(ivar,2)=vm
               varparam(ivar,3)=nm

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,4)=lambda0

C              read in n_imag factor and error
               read(28,*)xf,exf
               ix=nx+3
               x0(ix)=alog(xf)
               sx(ix,ix)=(exf/xf)**2
               lx(ix)=1

               do i=1,np
                read(28,*)vi(i),ni1(i)
               enddo
             close(28)

             buffer='mod449N.dat'
             buffer(7:7)=char(ivar+48)
             open(12,file=buffer,status='unknown')
             do i = 1,nwave
                 call verint(vi,alog(ni1),np,yi,wave(i))
                 write(12,*)wave(i),exp(yi)
             enddo
             close(12)

             nx = nx+3


           elseif (varident(ivar,1).eq.446)then
C            ** Variable cloud particle size distribution and composition
             read(27,1)rifile

             open(28,file=rifile,status='old')
C              Read mean radius and error
               read(28,*)r0,er0
               ix=nx+1

               if(MCMCflag.eq.1)then
                r0 = MCMCpr
                er0 = 1.0e-7*r0
               endif

               x0(ix)=alog(r0)
               sx(ix,ix)=(er0/r0)**2
               lx(ix)=1
C              Read radius variance and error
               read(28,*)dr,edr

               if(MCMCflag.eq.1)then
                dr = MCMCpvar
                edr = 1.0e-7*dr
               endif

               ix=nx+2
               x0(ix)=alog(dr)
               sx(ix,ix)=(edr/dr)**2
               lx(ix)=1

C              Read number of wavelengths and correlation length (wavelength/
C				wavenumbers)
               read(28,*)np,clen
               varparam(ivar,1)=np


               call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Error in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files should match'
                print*,rifile,np
                print*,opfile,nwave
                error stop 1
               endif

               varparam(ivar,2)=clen

C              read reference wavelength and nr at that wavelength
               read(28,*)vm,nm
               if(MCMCflag.eq.1)then
                nm = MCMCreal
               endif
               varparam(ivar,3)=vm
               varparam(ivar,4)=nm

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,5)=lambda0
C              read fraction and error
               read(28,*)dr,edr
               ix=nx+3
               j446=ix
               x0(ix)=dr
               sx(ix,ix)=edr**2
               do i=1,np             
                read(28,*)vi(i),nimag,err,nimag1,err1
                if(MCMCflag.eq.1)then
                 nimag = MCMCimag(i)
                 err = 0.1*nimag
                endif
                ix=nx+3+i
                if(i.eq.1.or.clen.gt.0.0)then
                 x0(ix)=alog(nimag)
                 sx(ix,ix)=(err/nimag)**2
                 lx(ix)=1
                 vx(ix)=vi(i)
                endif
                if(clen.gt.0) then
                 ix=nx+3+np+i
                 x0(ix)=alog(nimag1)
                 sx(ix,ix)=(err1/nimag1)**2
                 lx(ix)=1
                 vx(ix)=vi(i)
                else
                 if(i.eq.1)then
                  ix=nx+4+i
                  x0(ix)=alog(nimag1)
                  sx(ix,ix)=(err1/nimag1)**2
                  lx(ix)=1
                  vx(ix)=vi(i)
                 endif
                endif               
               enddo
             close(28)
             do i=1,2*np+3
              ix=nx+i
             enddo

             if(clen.gt.0.0)then
              do i=1,np
               do j=i+1,np
                delv = vi(i)-vi(j)
                arg = abs(delv/clen)
                xfac = exp(-arg)
C                xfac = exp(-arg*arg)
                if(xfac.ge.SXMINFAC)then  

                 sx(nx+3+i,nx+3+j)=
     &  sqrt(sx(nx+3+i,nx+3+i)*sx(nx+3+j,nx+3+j))*xfac
                 sx(nx+3+j,nx+3+i)=sx(nx+3+i,nx+3+j)

                 sx(nx+3+np+i,nx+3+np+j)=
     &  sqrt(sx(nx+3+np+i,nx+3+np+i)*sx(nx+3+np+j,nx+3+np+j))*xfac
                 sx(nx+3+np+j,nx+3+np+i)=sx(nx+3+np+i,nx+3+np+j)
                endif
               enddo
              enddo

              nx = nx+3+2*np

             else

              nx = nx + 5

             endif



           elseif (varident(ivar,1).eq.445)then
C            ** Variable cloud particle size distribution and composition using Maltmieser coated sphere model **
             read(27,1)rifile

             open(28,file=rifile,status='old')	!open cloud.dat
C              Read mean radius and error
               read(28,*)r0,er0
               ix=nx+1				!nx = number of elements in state vector
               x0(ix)=alog(r0)			!set a priori vector at position ix to the log of the mean radius
               sx(ix,ix)=(er0/r0)**2		!set a priori covar matrix at position (ix,ix) to (error/mean radius)^2
               lx(ix)=1				!set log flag
C              Read radius variance and error
               read(28,*)dr,edr
               ix=nx+2
               x0(ix)=alog(dr)			!do the same with the radius variance at the next position in the a priori vector and covar matrix
               sx(ix,ix)=(edr/dr)**2
               lx(ix)=1

C              Read ratio of shell volume wrt total volume of particle, with error                
               read(28,*)csx,cserr
               if((csx.ge.1).or.(csx.le.0))then
                print*,'Error readapriori:'
                print*,'csx must be between 0 and 1'
                print*,'csx = ', csx
                error stop 1
               endif
               if((csx+cserr.ge.1).and.(csx-cserr.le.0))then
                print*,'Error readapriori:'
                print*,'cserr too large'
                print*,'csx+cserr = ', csx+cserr
                print*,'csx-cserr = ', csx-cserr
                error stop 1
               endif
               ix=nx+3
               x0(ix)=alog(csx)
               sx(ix,ix)=(cserr/csx)**2
               lx(ix)=1

C              Read number of wavelengths and correlation length (wavelength/
C				wavenumbers)
               read(28,*)np,clen
               varparam(ivar,1)=np

C		Read .xsc file and get extinction cross-sec and sing-scat albedo for each aerosol type (both output in variable xsec) for each wavelength (wave)
               call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Error in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files should match'
                print*,rifile,np
                print*,opfile,nwave
                error stop 1
               endif

               varparam(ivar,2)=clen

C              read reference wavelength and nr at that wavelength (core,then shell)
               read(28,*)vm,nm,nmshell
               varparam(ivar,3)=vm
               varparam(ivar,4)=nm
               varparam(ivar,6)=nmshell

C              read x-section normalising wavelength (-1 to not normalise)
               read(28,*)lambda0
               varparam(ivar,5)=lambda0
               do i=1,np             
                read(28,*)vi(i),nimag,err,nimagshell,errshell	!wavelength, core imag RI, shell imag RI
                ix=nx+3+i
                x0(ix)=alog(nimag)		!set next position in a priori vector to core imag RI
                sx(ix,ix)=(err/nimag)**2	!set a priori covariance matrix
                lx(ix)=1
                vx(ix)=vi(i)
                x0(ix+np)=alog(nimagshell)  !ditto with shell imag RI
                sx(ix+np,ix+np)=(errshell/nimagshell)**2
                lx(ix+np)=1
                vx(ix+np)=vi(i)
               enddo
             close(28)

             do i=1,np
              do j=i+1,np
               delv = vi(i)-vi(j)
               arg = abs(delv/clen)
               xfac = exp(-arg)
C               xfac = exp(-arg*arg)
               if(xfac.ge.SXMINFAC)then  
                sx(nx+3+i,nx+3+j)=
     & sqrt(sx(nx+3+i,nx+3+i)*sx(nx+3+j,nx+3+j))*xfac
                sx(nx+3+j,nx+3+i)=sx(nx+3+i,nx+3+j)
                sx(nx+3+i+np,nx+3+j+np)=
     & sqrt(sx(nx+3+i+np,nx+3+i+np)*sx(nx+3+j+np,nx+3+j+np))*xfac
                sx(nx+3+j+np,nx+3+i+np)=sx(nx+3+i+np,nx+3+j+np)
               endif
              enddo
             enddo

             nx = nx+3+(np*2)
                            elseif (varident(ivar,1).eq.443)then
C            ** Cloud with variable top pressure, deep value and power 
C				law cross section with variable index. Currently only
C				works for MultiNest


               if(MCMCflag.ne.1)then
               print*, 'Error in readapriori.f. MultiNest cloud'
               print*, 'is being used in Optimal Estimation mode'
               error stop 1
               else 
                hknee = MCMCtop
                xdeep = MCMCdeep
                
               eknee = 0.5*MCMCtop
               edeep = 0.5*MCMCdeep
       
               ix = nx+1
			   if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
               sx(ix,ix)=err**2
               ix=nx+2
               x0(ix) = hknee
               sx(ix,ix) = eknee**2
               ix = nx+3
               ascat = MCMCscat
               escat = 0.1*MCMCscat
               x0(ix) = ascat
               sx(ix,ix) = escat**2
               
               nx = nx+3

              
			   varparam(ivar,1)=-ascat
             
 			endif
                            elseif (varident(ivar,1).eq.442) then
C            ** Cloud with variable top and base pressures, deep value and power 
C				law cross section with variable index. Currently only
C				works for MultiNest


               if(MCMCflag.ne.1)then
               print*, 'Error in readapriori.f. MultiNest cloud'
               print*, 'is being used in Optimal Estimation mode'
               error stop 1
               else 
                hknee = MCMChknee
                xdeep = MCMCdeep
                htop = MCMCtop
                
                eknee = 0.5*MCMChknee
                etop = 0.5*MCMCtop
               edeep = 0.5*MCMCdeep
       
               ix = nx+1
			   if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
               sx(ix,ix)=err**2
               ix=nx+2
               x0(ix) = hknee
               sx(ix,ix) = eknee**2
               ix = nx+3
               x0(ix) = htop
               sx(ix,ix) = etop**2
               ix = nx+4
               ascat = MCMCscat
               escat = 0.1*MCMCscat
               x0(ix) = ascat
               sx(ix,ix) = escat**2
               
               nx = nx+4

              
			   varparam(ivar,1)=-ascat
             
 			endif       
                            elseif (varident(ivar,1).eq.441) then
C            ** Haze with variable base pressure & opacity,  and power 
C     law cross section with variable index, with opaque grey cloud beneath.
                              
C		 Currently only works for MultiNest


               if(MCMCflag.ne.1)then
               print*, 'Error in readapriori.f. MultiNest cloud'
               print*, 'is being used in Optimal Estimation mode'
               error stop 1
               else 
                hknee = MCMChknee
                xdeep = MCMCdeep
                
                eknee = 0.5*MCMChknee
               edeep = 0.5*MCMCdeep
       
               ix = nx+1
			   if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
              else
                print*,'Error in readapriori. xdeep must be > 0.0'
                error stop 1
              endif
              err = edeep/xdeep
               sx(ix,ix)=err**2
               ix=nx+2
               x0(ix) = hknee
               sx(ix,ix) = eknee**2
               ix = nx+3
               ascat = MCMCscat
               escat = 0.1*MCMCscat
               x0(ix) = ascat
               sx(ix,ix) = escat**2
               
               nx = nx+3

              
			   varparam(ivar,1)=-ascat
             
 			endif       
                     elseif (varident(ivar,1).eq.440)then
C     Benneke 2015 cloud parameterisation. Variable cloud base height, cloud profile
C     shape factor, condensate mole fraction (amount) and variable radius.                  C     Refractive index is taken from lab data for a specific species and needs
C     to be provided. Log-normal distribution with variance 2.             
C     
               print*, 'Benneke cloud model in use'
	       print*, 'Model still under development'
               if(MCMCflag.ne.1)then
               print*, 'Error in readapriori.f. MultiNest cloud'
               print*, 'is being used in Optimal Estimation mode'
               error stop 1
               else 
C            ** Variable cloud particle size distribution and composition

C              Read variance
               read(27,*)v0

                pknee = 10**MCMChknee
                xdeep = MCMCdeep
                shape = MCMCshape
                
                eknee = 0.5*MCMChknee
                edeep = 0.5*MCMCdeep
                eshape = 0.5*MCMCshape
                
                r0 = MCMCpr
                er0 = 1.0e-7*r0
C     endif

                varparam(ivar,1)=r0
                varparam(ivar,2)=v0

               ix=nx+1
               x0(ix)=pknee
               sx(ix,ix)=(eknee/pknee)**2
               lx(ix)=1

               ix=nx+2
               x0(ix)=xdeep
               sx(ix,ix)=(edeep/xdeep)**2
               lx(ix)=1

               ix=nx+3
               x0(ix)=alog(shape)
               sx(ix,ix)=(eshape/shape)**2
               lx(ix)=1

C              Read number of wavelengths 
               rifile='refindex.dat'

               open(28,file=rifile,status='old')
               read(28,*)np
               close(28)

               call get_xsecA(opfile,nmode,nwave,wave,xsec)
               if(np.ne.nwave)then
       print*,'Error in readapriori.f. Number of wavelengths in ref.'
       print*,'index file does not match number of wavelengths in'
       print*,'xsc file. Wavelengths in these two files should match'
                print*,rifile,np
                print*,opfile,nwave
                error stop 1
               endif

               varparam(ivar,2)=clen
               endif

             nx = nx+3

 
C **************** add mass variable  ***************
           elseif(varident(ivar,1).eq.333)then
C           **** surface ln(g) of planet *******
            ix = nx+1
            read(27,*)x0(ix),err
            sx(ix,ix) = err**2
            jlogg = ix
            jloggf = jlogg

            call readrefiplan(opfile,iplanet,xlat,radius)
            mass2 = 1e-20*10**(x0(ix))*(radius**2)/Grav
            if(idiag.gt.0)print*,'mass2 = ',mass2
            nx = nx+1


C **************** add mass variable  ***************
           elseif(varident(ivar,1).eq.334)then
C           **** copy part of the state vector to another place *******
C           **** useful for setting nimag of one cloud mode to be the same
C           **** as that for another cloud mode
            read(27,*)(varparam(ivar,i),i=1,3)


C **************** Sromovsky Cloud Model  ***************
           elseif(varident(ivar,1).eq.222)then
C           **** Larry's discrete cloud model *******
C           LTC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC opacity
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC base pressure
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC opacity
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC base pressure
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC opacity
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Tropospheric haze opacity
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Stratospheric haze opacity
            ix = nx+8
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           read in haze p1,p2,p3,n1,n2
            read(27,*)(varparam(ivar,j),j=1,5)

            nx = nx+8

C **************** Sromovsky Cloud Model with methane  ***************
           elseif(varident(ivar,1).eq.223)then
C           **** Larry's discrete cloud model with methane *******
C           LTC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC opacity
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC base pressure
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC opacity
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Methane depletion base pressure
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Methane depletion factor
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC opacity
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Tropospheric haze opacity
            ix = nx+8
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Stratospheric haze opacity
            ix = nx+9
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           read in haze p1,p2,p3,n1,n2
            read(27,*)(varparam(ivar,j),j=1,5)

            nx = nx+8

C **************** Sromovsky Cloud Model  ***************
           elseif(varident(ivar,1).eq.224)then
C           **** Larry's discrete cloud model, but extendable UTC  *******
C           LTC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC opacity
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC base pressure
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC opacity
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC base pressure
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC opacity
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC fsh
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Tropospheric haze opacity
            ix = nx+8
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Stratospheric haze opacity
            ix = nx+9
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           read in haze p1,p2,p3,n1,n2
            read(27,*)(varparam(ivar,j),j=1,5)

            nx = nx+9

C **************** Sromovsky Cloud Model  ***************
           elseif(varident(ivar,1).eq.225)then
C           **** Larry's discrete cloud model, but extendable UTC and
C           depleted methane  *******
C           LTC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC opacity
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC base pressure
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           MTC opacity
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC base pressure
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC opacity
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC fsh
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC tropopause cut-off rate
            ix = nx+8
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Tropospheric haze opacity
            ix = nx+9
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Stratospheric haze opacity
            ix = nx+10
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           Methane depletion factor
            ix = nx+11
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           read in haze p1,p2,p3,n1,n2
            read(27,*)(varparam(ivar,j),j=1,5)

            nx = nx+11

C **************** Two Cloud Model  ***************
           elseif(varident(ivar,1).eq.226)then
C           **** Simple two cloud model *******

C           LTC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC top pressure
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC fsh
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           LTC opacity
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1


C           UTC base pressure
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC top pressure
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC fsh
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           UTC opacity
            ix = nx+8
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

            nx = nx+8

C********************** Creme Brulee Model *******************************
           elseif(varident(ivar,1).eq.227)then
C           TC base pressure
            ix = nx+1
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           TC opacity
            ix = nx+2
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           TC fsh
            ix = nx+3
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           TC top pressure/CB base pressure
            ix = nx+4
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           CB opacity
            ix = nx+5
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           SH base pressure
            ix = nx+6
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           SH opacity
            ix = nx+7
            read(27,*)r0,err
            x0(ix)=alog(r0)
            sx(ix,ix) = (err/r0)**2
            lx(ix)=1

C           CB top pressure, specified as a ratio of the CB base pressure.
C           (for instance, if set to 0.2 then CB top pressure = 0.2 x CB base pressure)
C           If set to 0, default Creme Brulee model is used where CB top pressure = 0.9 x CB base pressure)
	    read(27,*)varparam(ivar,1)
            if(varparam(ivar,1).gt.0.9)then
             print*,'Error readapriori:'
             print*,'Varparam(ivar,1) must be less than 0.9'
             error stop 1
            endif

            nx = nx+7


C********************** ACS-MIR ILS model *******************************
           elseif(varident(ivar,1).eq.228)then

            ix = nx+1
            read(27,*)r0,err  !wavenumber offset at lowest wavenumber
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !wavenumber offset at highest wavenumber
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Offset of the second gaussian with respect to the first one (assumed spectrally constant)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !FWHM of the main gaussian at the lowest wavenumber
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !FWHM of the main gaussian at the highest wavenumber (Assumed linear variation)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Relative amplitude of the second gaussian with respect to the gaussian at lowest wavenumber
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Relative amplitude of the second gaussian with respect to the gaussian at highest wavenumber (linear variation)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

C********************** ACS-MIR ILS model *******************************
           elseif(varident(ivar,1).eq.229)then

            ix = nx+1
            read(27,*)r0,err  !wavenumber offset (first parameter of second order polynomial)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !wavenumber offset (second parameter of second order polynomial)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !wavenumber offset (third parameter of second order polynomial)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Offset of the second gaussian with respect to the first one (assumed spectrally constant)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !FWHM of the main gaussian
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Relative amplitude of the second gaussian with respect to the gaussian at lowest wavenumber
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1

            ix = nx+1
            read(27,*)r0,err  !Relative amplitude of the second gaussian with respect to the gaussian at highest wavenumber (linear variation)
            x0(ix)=r0
            sx(ix,ix)=err**2
            lx(ix)=0
            nx = nx + 1



           elseif(varident(ivar,1).eq.111)then
C           Multicomponent gaussian cloud
            read(27,*)nc
            varparam(ivar,1)=nc
            read(27,*)(varparam(ivar,1+i),i=1,nc)
            read(27,*)pknee,eknee
            read(27,*)xwid,ewid

            ix = nx+1
            x0(ix) = alog(pknee)
            lx(ix)=1

            sx(ix,ix) = (eknee/pknee)**2

            ix = nx+2
            x0(ix) = alog(xwid)
            lx(ix)=1

            sx(ix,ix) = (ewid/xwid)**2

            do i = 1,nc
             ix = nx+2+i
             read(27,*)xdeep,edeep
             if(xdeep.gt.0.0)then
                x0(ix)=alog(xdeep)
                lx(ix)=1
             else
               print*,'Error in readapriori (111). xdeep must be > 0.0'
               error stop 1
             endif

             err = edeep/xdeep
             sx(ix,ix)=err**2 

            enddo

            nx = nx+2+nc

           elseif(varident(ivar,1).eq.102)then
            ix = nx+1
            read(27,*)x0(ix),err
            sx(ix,ix) = err**2
            jfrac = ix
            nx=nx+1
           else
            print*,'vartype not recognised'
            error stop 1
           endif

         endif

         if(nx.gt.mx)then 
           print*,'NX > MX ',nx,mx
           error stop 1
         endif

10    continue
C     If both mass and radius being retrieved then we need to update
C     the mass using the a priori log(g) AND radius
      if(jrad.gt.0.and.jlogg.gt.0)then
         mass2 = 1e-20*10**(x0(jlogg))*(radius2**2)/Grav
      endif

      if(idiag.gt.0)print*,'Total number of variables (nx) : ',nx

      close(27)


      if(lin.eq.2.or.lin.eq.3.or.lin.eq.4)then
       if(idiag.gt.0)then
        print*,'Readapriori: previous retrieval being used to
     1 update apriori'
       endif
       call readraw(lpre,xlatx,xlonx,nprox,nvarx,varidentx,
     1  varparamx,jsurfx,jalbx,jxscx,jtanx,jprex,jradx,jloggx,
     2  jfracx,nxx,xnx,sxx)

       xdiff = abs(xlat-xlatx)
       if(xdiff.gt.5.0)then
         print*,'Readapriori: Aborting - latitudes inconsistent'
         print*,xlatx,xlat
         error stop 1
       endif
       if(nprox.ne.npro)then
         print*,'Readapriori: Aborting - npro inconsistent'
         print*,nprox,npro
         error stop 1
       endif

       ioffx=0

       do 21 ivarx=1,nvarx
        npx=1
        if(varidentx(ivarx,1).le.100)then
          npx=npvar(varidentx(ivarx,3),npro,varparamx(ivarx,1))
        endif
        if(varidentx(ivarx,1).eq.888)npx=int(varparamx(ivarx,1))
        if(varidentx(ivarx,1).eq.887)npx=int(varparamx(ivarx,1))
        if(varidentx(ivarx,1).eq.444)then
         if(varparamx(ivarx,2).gt.0.0)then
          npx=2+int(varparamx(ivarx,1))
         else
          npx = 3
         endif
        endif
        if(varidentx(ivarx,1).eq.445)npx=3+int(varparamx(ivarx,1))
        if(idiag.gt.0)print*,'ivarx, npx = ',ivarx,npx
     
        ioff=0
        do 22 ivar=1,nvar
         np=1
         if(varident(ivar,1).le.100)then
           np=npvar(varident(ivar,3),npro,varparam(ivar,1))
         endif
         if(varident(ivar,1).eq.888)np=int(varparam(ivar,1))
         if(varident(ivar,1).eq.887)np=int(varparam(ivar,1))
         if(varident(ivar,1).eq.444)then
          if(varparam(ivar,2).gt.0.0)then
           np=2+int(varparam(ivar,1))
          else
           np = 3
          endif
         endif
         if(varident(ivar,1).eq.445)np=3+int(varparam(ivar,1))
         if(idiag.gt.0)print*,'ivar, np = ',ivar,np


         if(varidentx(ivarx,1).eq.varident(ivar,1))then
          if(varidentx(ivarx,2).eq.varident(ivar,2))then
           if(varidentx(ivarx,3).eq.varident(ivar,3))then

            if(varidentx(ivarx,3).eq.28)then
             if(varparamx(ivarx,1).eq.varparam(ivar,1))then
 
              if(idiag.gt.0)then
               print*,'A:Updating variable : ',ivar,' :  ',
     1           (varident(ivar,j),j=1,3)
              endif
              do i=1,np
               x0(ioff+i)=xnx(ioffx+i)
               do j=1,np
                sx(ioff+i,ioff+j)=sxx(ioffx+i,ioffx+j)
               enddo
              enddo

             endif             
            else

             if(idiag.gt.0)then
              print*,'B:Updating variable : ',ivar,' :  ',
     1 		(varident(ivar,j),j=1,3)
             endif
             do 33 i=1,np
              x0(ioff+i)=xnx(ioffx+i)
              do 34 j=1,np
               sx(ioff+i,ioff+j)=sxx(ioffx+i,ioffx+j)
34            continue
33           continue
            
            endif

           endif
          endif
         endif

         ioff=ioff+np

22      continue

        ioffx = ioffx+npx
 
21     continue

      endif



C     Write out x-data to temporary .str file for later routines.
      if(lin.eq.3.or.lin.eq.4)then

C       if(idiag.gt.0)print*,xlatx,nvarx
C       do i=1,nvarx
C        if(idiag.gt.0)print*,(varidentx(i,j),j=1,3)
C       enddo
C       do i=1,nvarx
C        if(idiag.gt.0)print*,(varparamx(i,j),j=1,mparam)
C       enddo
C       if(idiag.gt.0)print*,nprox
C       if(idiag.gt.0)print*,nxx,(xnx(i),i=1,nxx
C       if(idiag.gt.0)print*,jsurfx,jalbx,jxscx,jtanx,jprex,jradx,jloggx,
C     2  jfracx

       call writextmp(runname,xlatx,xlonx,nvarx,varidentx,
     1  varparamx,nprox,nxx,xnx,sxx,jsurfx,jalbx,jxscx,jtanx,
     2  jprex,jradx,jloggx,jfracx)
      endif

      return

      end
