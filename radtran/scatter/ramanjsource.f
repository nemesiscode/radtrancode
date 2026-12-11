      SUBROUTINE RAMANJSOURCE(VV,NLAY,FMEAN)
C     ***********************************************************************
C     Subroutine to calculate Raman source functions using outline
C     method suggested by Sromovsky (2005)
C
C     Input variables
C	VV	REAL	Calculation wavenumber
C	NLAY	INTEGER	Number of atmospheric layers
C	FMEAN(NLAY) REAL	density-weight sphere-integrated flux
C				for each layer (W cm-2 micron-1)
C    
C     Output variable
C	None returned, but Raman-scattered light added to source function
C       matrix JRAMAN(1000,MAXSCATLAY) at longer wavelengths, held in a
C       COMMON block, which is later added to the thermal emission 
C       source function by double1.f.
C
C     Pat Irwin	7/6/21
C
C     ***********************************************************************

      IMPLICIT NONE
      INCLUDE '../includes/arrdef.f'
     
      REAL FMEAN(MAXSCATLAY),VV,LAMBDA,H2ABUND(MAXSCATLAY)
      integer idiag,iquiet,NLAY,I
      common/diagnostic/idiag,iquiet
      INTEGER ILAMBDA,IRAMAN,NRAMAN,ILAMBDA0
      REAL DENS(MAXSCATLAY),FPRAMAN(MAXSCATLAY)
      REAL JRAMAN(1000,MAXSCATLAY),VRAM0,VRAMST
      REAL PI,KWT
      REAL LAMBDA0,DNU,FPARA
      DOUBLE PRECISION SPECS1,SPECQ,SPECS0,SPEC,SIG
      LOGICAL RAMAN
      REAL FRAMAN,LAMLO,LAMHI
      COMMON/RAMAN/RAMAN,DENS,JRAMAN,VRAM0,VRAMST,NRAMAN,FPRAMAN,
     1 H2ABUND,IRAMAN,KWT,FRAMAN,LAMLO,LAMHI

      REAL DNUS0,DNUS1,DNUQ

      PARAMETER(PI=3.1415927)
C     Wavenumber shifts of S0, S1 and combined 'Q' transitions 
C     See Sromovsky (2005)
      PARAMETER(DNUS0=354.69,DNUS1=587.07,DNUQ=4161.0)

      LAMBDA0=1E4/VV
      CALL RAMANXSEC(LAMBDA0,SPECS0,SPECS1,SPECQ)

C     Deposit spectral source conservatively onto Raman bins.
      DO I=1,NLAY
        FPARA=FPRAMAN(I)
        SIG=DBLE(FMEAN(I))*DBLE(H2ABUND(I))/2.0D0

        SPEC=SIG*SPECS0*DBLE(FPARA)*DBLE(KWT)
        CALL RAMANMAP(VV,DNUS0,LAMLO,LAMHI,VRAM0,VRAMST,
     1                NRAMAN,SPEC,JRAMAN(1,I))

        SPEC=SIG*SPECS1*DBLE(1.0-FPARA)*DBLE(KWT)
        CALL RAMANMAP(VV,DNUS1,LAMLO,LAMHI,VRAM0,VRAMST,
     1                NRAMAN,SPEC,JRAMAN(1,I))

        SPEC=SIG*SPECQ*DBLE(KWT)
        CALL RAMANMAP(VV,DNUQ,LAMLO,LAMHI,VRAM0,VRAMST,
     1                NRAMAN,SPEC,JRAMAN(1,I))
      ENDDO
      RETURN
      END

C     Conservative remapping from source wavelength interval.
C     SRC units: per cm-1 (ISPACE=0), per micron (ISPACE=1).
      SUBROUTINE RAMANMAP(VV,DNU,LO,HI,V0,DV,N,SRC,JR)
      IMPLICIT NONE
      INTEGER N,J,J1,J2,IRAMSPACE
      COMMON/RAMANSPACE/IRAMSPACE
      REAL VV,DNU,LO,HI,V0,DV,JR(*)
      DOUBLE PRECISION SRC,AA,TL,TH,SL,SH,AL,AH,Z1,Z2,W

      AA=DBLE(DNU)/1D4
      IF(VV.LE.DNU.OR.HI.LE.LO.OR.DV.LE.0.)RETURN

C     Restrict source interval to covered target grid.
      TL=DBLE(V0)-0.5D0*DBLE(DV)
      TH=DBLE(V0)+(DBLE(N)-0.5D0)*DBLE(DV)
      SL=1D0/(1D0/TL+AA)
      SH=1D0/(1D0/TH+AA)
      AL=MAX(DBLE(LO),SL)
      AH=MIN(DBLE(HI),SH)
      IF(AH.LE.AL)RETURN

      Z1=1D0/(1D0/AL-AA)
      Z2=1D0/(1D0/AH-AA)
      J1=MAX(1,INT((Z1-DBLE(V0))/DBLE(DV))-1)
      J2=MIN(N,INT((Z2-DBLE(V0))/DBLE(DV))+3)

      DO J=J1,J2
        TL=DBLE(V0)+(DBLE(J)-1.5D0)*DBLE(DV)
        TH=TL+DBLE(DV)
        SL=1D0/(1D0/TL+AA)
        SH=1D0/(1D0/TH+AA)
        AL=MAX(DBLE(LO),SL)
        AH=MIN(DBLE(HI),SH)
        IF(AH.GT.AL)THEN
          IF(IRAMSPACE.EQ.0)THEN
C           Source per cm-1: energy ratio integrated in nu.
            W=((1D0/AL-1D0/AH)-AA*LOG(AH/AL))/
     1        (1D0/TL-1D0/TH)
          ELSEIF(IRAMSPACE.EQ.1)THEN
C           Source per micron: energy ratio integrated in lambda.
            W=(AH-AL)*(1D0-AA*(AL+AH)*0.5D0)/
     1        DBLE(DV)
          ELSE
            STOP 'RAMANMAP: invalid ISPACE'
          ENDIF
          JR(J)=JR(J)+SNGL(SRC*W)
        ENDIF
      ENDDO
      END
