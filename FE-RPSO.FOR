C	High fidelity RPSO vKK01
C	v22 June 2018
C	one seed at a time
C	one all clubed output file
C     -----------------------------------------------------------------
      PARAMETER (N=50,NN=40,MX=100,NSTEP=10,ITRN=100,NSIGMA=1,ITOP=3)
      PARAMETER (NPRN=1) ! DISPLAYS RESULTS AT EVERY 100 TH ITERATION
C     PARAMETER(N=50,NN=25,MX=100,NSTEP=9,ITRN=10000,NSIGMA=1,ITOP=3)
C     PARAMETER (N=100,NN=15,MX=100,NSTEP=9,ITRN=10000,NSIGMA=1,ITOP=3)
C     IN CERTAIN CASES THE ONE OR THE OTHER SPECIFICATION WORKS BETTER
C     DIFFERENT SPECIFICATIONS OF PARAMETERS MAY SUIT DIFFERENT TYPES
C     OF FUNCTIONS OR DIMENSIONS - ONE HAS TO DO SOME TRIAL AND ERROR
C     -----------------------------------------------------------------
C     N = POPULATION SIZE. IN MOST OF THE CASES N=30 IS OK. ITS VALUE
C     MAY BE INCREASED TO 50 OR 100 TOO. THE PARAMETER NN IS THE SIZE OF
C     RANDOMLY CHOSEN NEIGHBOURS. 15 TO 25 (BUT SUFFICIENTLY LESS THAN
C     N) IS A GOOD CHOICE. MX IS THE MAXIMAL SIZE OF DECISION VARIABLES.
C     IN F(X1, X2,...,XM) M SHOULD BE LESS THAN OR EQUAL TO MX. ITRN IS
C     THE NO. OF ITERATIONS. IT MAY DEPEND ON THE PROBLEM. 200(AT LEAST)
C     TO 500 ITERATIONS MAY BE GOOD ENOUGH. BUT FOR FUNCTIONS LIKE
C     ROSENBROCKOR,GRIEWANK OF LARGE SIZE (SAY M=30) IT IS NEEDED THAT
C     ITRN IS LARGE, SAY 5000 OR EVEN 10000.
C     SIGMA INTRODUCES PERTURBATION & HELPS THE SEARCH JUMP OUT OF LOCAL
C     OPTIMA. FOR EXAMPLE : RASTRIGIN FUNCTION OF DMENSION 3O OR LARGER
C     NSTEP DOES LOCAL SEARCH BY TUNNELLING AND WORKS WELL BETWEEN 5 AND
C     15, WHICH IS MUCH ON THE HIGHER SIDE.
C     ITOP <=1 (RING); ITOP=2 (RING AND RANDOM); ITOP=>3 (RANDOM)
C     NSIGMA=0 (NO CHAOTIC PERTURBATION);NSIGMA=1 (CHAOTIC PERTURBATION)
C     NOTE THAT NSIGMA=1 NEED NOT ALWAYS WORK BETTER (OR WORSE)
C     SUBROUTINE FUNC( ) DEFINES OR CALLS THE FUNCTION TO BE OPTIMIZED.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /RNDM/IU,IV
      COMMON NFCALL
      DIMENSION param(100)
      integer dum1, dum2
      DIMENSION X(N,MX),V(N,MX),A(MX),VI(MX),TIT(50)
      DIMENSION XX(N,MX),F(N),V1(MX),V2(MX),V3(MX),V4(MX),BST(MX)
C     A1 A2 AND A3 ARE CONSTANTS AND W IS THE INERTIA WEIGHT.
C     OCCASIONALLY, TINKERING WITH THESE VALUES, ESPECIALLY A3, MAY BE
C     NEEDED.
      DATA A1,A2,A3,W,SIGMA /.5D00,.5D00,.0005D00,.5D00,1.D-03/
      EPSILON=1.D-08 ! ACCURACY NEEDED FOR TERMINATON
C     --------------------CHOOSING THE TEST FUNCTION ------------------'

      OPEN(7,FILE='FE_Input.txt')
      READ(7,*) param(1:9)
      READ(7,*) param(10:11)
      READ(7,*) param(12:15)     
      READ(7,*) param(16)
      READ(7,*) param(17:26)
      READ(7, *) param(27)
      IF(param(27).GT.0)THEN
      dum1 = int(param(27))
      READ(7,*)(param(27 + I),I=1,dum1)
      ENDIF
      READ(7,*) param(28 + dum1)
      READ(7,*)param(29 + dum1)
      dum2 = int(param(29  + dum1))
      READ(7,*)(param(29 + dum1 + I),I=1,dum2)
 
      M = 4
      FFMIN=1.D30
      LCOUNT=0
      NFCALL=0
      WRITE(*,*)'4-DIGITS SEED FOR RANDOM NUMBER GENERATION'
      READ(*,*) IU
      DATA FMIN /1.0E30/
C     GENERATE N-SIZE POPULATION OF M-TUPLE PARAMETERS X(I,J) RANDOMLY
      DO I=1,N
        DO J=1,M
        CALL RANDOM(RAND)
        X(I,J)=(RAND - 0.5) * 180
C     WE GENERATE RANDOM(-5,5). HERE MULTIPLIER IS 10. TINKERING IN SOME
C     CASES MAY BE NEEDED
         ENDDO
        F(I)=1.0D30
      ENDDO
C     INITIALISE VELOCITIES V(I) FOR EACH INDIVIDUAL IN THE POPULATION
      DO I=1,N
      DO J=1,M
      CALL RANDOM(RAND)
C      V(I,J)=(RAND-0.5D+00)
       V(I,J)=(RAND - 0.5) * 180
      ENDDO
      ENDDO
       OPEN(9,FILE='PSO_Output.txt')

      DO 100 ITER=1,ITRN
         write(*, *) '...', ITER, '/', ITRN
		write(9,*)'...', ITER, '/', ITRN

C     LET EACH INDIVIDUAL SEARCH FOR THE BEST IN ITS NEIGHBOURHOOD
        DO I=1,N
           DO J=1,M
           A(J)=X(I,J)
           VI(J)=V(I,J)
           ENDDO
           CALL LSRCH(A,M,VI,NSTEP,FI, param)
           IF(FI.LT.F(I)) THEN
            F(I)=FI
            DO IN=1,M
            BST(IN)=A(IN)
            ENDDO
C     F(I) CONTAINS THE LOCAL BEST VALUE OF FUNCTION FOR ITH INDIVIDUAL
C     XX(I,J) IS THE M-TUPLE VALUE OF X ASSOCIATED WITH LOCAL BEST F(I)
             DO J=1,M
             XX(I,J)=A(J)
             ENDDO
             ENDIF
        ENDDO
C      NOW LET EVERY INDIVIDUAL RANDOMLY COSULT NN(<<N) COLLEAGUES AND
C      FIND THE BEST AMONG THEM
      DO I=1,N
C     ------------------------------------------------------------------
      IF(ITOP.GE.3) THEN
C     RANDOM TOPOLOGY ******************************************
C     CHOOSE NN COLLEAGUES RANDOMLY AND FIND THE BEST AMONG THEM
          BEST=1.0D30
           DO II=1,NN
                 CALL RANDOM(RAND)
               NF=INT(RAND*N)+1
                IF(BEST.GT.F(NF)) THEN
                 BEST=F(NF)
                NFBEST=NF
                 ENDIF
            ENDDO
      ENDIF
C----------------------------------------------------------------------
      IF(ITOP.EQ.2) THEN
C     RING + RANDOM TOPOLOGY ******************************************
C     REQUIRES THAT THE SUBROUTINE NEIGHBOR IS TURNED ALIVE
       BEST=1.0D30
          CALL NEIGHBOR(I,N,I1,I3)
          DO II=1,NN
                IF(II.EQ.1) NF=I1
                 IF(II.EQ.2) NF=I
                  IF(II.EQ.3) NF=I3
                      IF(II.GT.3) THEN
                     CALL RANDOM(RAND)
                      NF=INT(RAND*N)+1
                     ENDIF
                  IF(BEST.GT.F(NF)) THEN
                  BEST=F(NF)
                  NFBEST=NF
                 ENDIF
             ENDDO
       ENDIF
C---------------------------------------------------------------------
      IF(ITOP.LE.1) THEN
C     RING TOPOLOGY **************************************************
C     REQUIRES THAT THE SUBROUTINE NEIGHBOR IS TURNED ALIVE
        BEST=1.0D30
           CALL NEIGHBOR(I,N,I1,I3)
              DO II=1,3
              IF (II.NE.I) THEN
             IF(II.EQ.1) NF=I1
              IF(II.EQ.3) NF=I3
                  IF(BEST.GT.F(NF)) THEN
                   BEST=F(NF)
                   NFBEST=NF
                  ENDIF
                  ENDIF
            ENDDO
       ENDIF
C---------------------------------------------------------------------
C     IN THE LIGHT OF HIS OWN AND HIS BEST COLLEAGUES EXPERIENCE, THE
C     INDIVIDUAL I WILL MODIFY HIS MOVE AS PER THE FOLLOWING CRITERION
C     FIRST, ADJUSTMENT BASED ON ONES OWN EXPERIENCE
C     AND OWN BEST EXPERIENCE IN THE PAST (XX(I))
           DO J=1,M
           CALL RANDOM(RAND)
           V1(J)=A1*RAND*(XX(I,J)-X(I,J))
C     THEN BASED ON THE OTHER COLLEAGUES BEST EXPERIENCE WITH WEIGHT W
C     HERE W IS CALLED AN INERTIA WEIGHT 0.01< W < 0.7
C     A2 IS THE CONSTANT NEAR BUT LESS THAN UNITY
           CALL RANDOM(RAND)
           V2(J)=V(I,J)
           IF(F(NFBEST).LT.F(I)) THEN
           V2(J)=A2*W*RAND*(XX(NFBEST,J)-X(I,J))
           ENDIF
C     THEN SOME RANDOMNESS AND A CONSTANT A3 CLOSE TO BUT LESS THAN UNITY
           CALL RANDOM(RAND)
           RND1=RAND
           CALL RANDOM(RAND)
            V3(J)=A3*RAND*W*RND1
C            V3(J)=A3*RAND*W
C     THEN ON PAST VELOCITY WITH INERTIA WEIGHT W
           V4(J)=W*V(I,J)
C     FINALLY A SUM OF THEM
           V(I,J)= V1(J)+V2(J)+V3(J)+V4(J)
           ENDDO
      ENDDO
C     CHANGE X
      DO I=1,N
      DO J=1,M
      RANDS=0.D00
C     ------------------------------------------------------------------
      IF(NSIGMA.EQ.1) THEN
       CALL RANDOM(RAND) ! FOR CHAOTIC PERTURBATION
       IF(DABS(RAND-.5D00).LT.SIGMA) RANDS=RAND-0.5D00
C     SIGMA CONDITIONED RANDS INTRODUCES CHAOTIC ELEMENT IN TO LOCATION
C     IN SOME CASES THIS PERTURBATION HAS WORKED VERY EFFECTIVELY WITH
C     PARAMETER (N=100,NN=15,MX=100,NSTEP=9,ITRN=100000,NSIGMA=1,ITOP=2)
      ENDIF
C     -----------------------------------------------------------------
      X(I,J)=X(I,J)+V(I,J)*(1.D00+RANDS)
      ENDDO
      ENDDO
       DO I=1,N
         IF(F(I).LT.FMIN) THEN
         FMIN=F(I)
         II=I
         DO J=1,M
         BST(J)=XX(II,J)
         ENDDO
         ENDIF
         ENDDO
      IF(LCOUNT.EQ.NPRN) THEN
      LCOUNT=0
      WRITE(*,*)'OPTIMAL SOLUTION UPTO THIS (FUNCTION CALLS=',NFCALL,')'
	WRITE(9,*)'OPTIMAL SOLUTION UPTO THIS (FUNCTION CALLS=',NFCALL,')'
      WRITE(*,*)'X = ',(BST(J),J=1,M),' MIN F = ',FMIN
	WRITE(9,*)'X = ',(BST(J),J=1,M),' MIN F = ',FMIN
C      WRITE(*,*)'NO. OF FUNCTION CALLS = ',NFCALL
      IF(DABS(FFMIN-FMIN).LT.EPSILON) GOTO 999
      FFMIN=FMIN
      ENDIF
      LCOUNT=LCOUNT+1
  100 CONTINUE
  999 WRITE(*,*)'------------------------------------------------------'
	WRITE(9,*)'------------------------------------------------------'

      WRITE(*,*)'FINAL X = ',(BST(J),J=1,M),' FINAL MIN F = ', ABS(FMIN)
	WRITE(9,*)'FINAL X = ',(BST(J),J=1,M),' FINAL MIN F = ', ABS(FMIN)

      WRITE(*,*)'NO. OF VARIABLES=',M,'  END.'
	WRITE(9,*)'NO. OF VARIABLES=',M,'  END.'
      END
C     ----------------------------------------------------------------
      SUBROUTINE LSRCH(A,M,VI,NSTEP,FI, param)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON NFCALL
      COMMON /RNDM/IU,IV
      INTEGER IU,IV
      DIMENSION param(*)
      DIMENSION A(*),B(100),VI(*)
      AMN=1.0D30
      DO J=1,NSTEP
         DO JJ=1,M
         B(JJ)=A(JJ)+(J-(NSTEP/2)-1)*VI(JJ)
         ENDDO
      CALL FUNC(B,M,FI, param)
        IF(FI.LT.AMN) THEN
        AMN=FI
        DO JJ=1,M
        A(JJ)=B(JJ)
        ENDDO
        ENDIF
      ENDDO
      FI=AMN
      RETURN
      END
C     -----------------------------------------------------------------
C     THIS SUBROUTINE IS NEEDED IF THE NEIGHBOURHOOD HAS RING TOPOLOGY
C     EITHER PURE OR HYBRIDIZED
       SUBROUTINE NEIGHBOR(I,N,J,K)
       IF(I-1.GE.1 .AND. I.LT.N) THEN
       J=I-1
       K=I+1
       ELSE
       IF(I-1.LT.1) THEN
       J=N-I+1
       K=I+1
       ENDIF
       IF(I.EQ.N) THEN
       J=I-1
       K=1
       ENDIF
       ENDIF
       RETURN
       END
C     -----------------------------------------------------------------
      SUBROUTINE RANDOM(RAND1)
       DOUBLE PRECISION  RAND1
       COMMON /RNDM/IU,IV
      INTEGER IU,IV
       RAND=REAL(RAND1)
       IV=IU*65539
       IF(IV.LT.0) THEN
       IV=IV+2147483647+1
       ENDIF
       RAND=IV
       IU=IV
       RAND=RAND*0.4656613E-09
       RAND1=DBLE(RAND)
       RETURN
       END
C     -----------------------------------------------------------------

      SUBROUTINE FUNC(X, M, F, param)

      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      common/sgaparam/ipopsize,lchrom,maxgen,ncross,
     -                nmute,pcross,pmute,nparam
      DIMENSION X(*), param(*)
      COMMON /RNDM/IU,IV
      integer dum1, dum2
      REAL rm
      DIMENSION V(18000,12), W(18000,12)
      DIMENSION DGP(3),NOD(420,9),Y(9),KIND(18000),
     >BB(8,45),BTD(45,8),BTDB(45,45),ESM(45,45),D(8,8),WF(3),
     >XG(2000),YG(2000),GSM(3600000),GP(2),ELOAD(9),
     >THETA(20),C(9),EBS(45,45),MAS(45,45),NDOFSB(10),
     >NBC(4),ESM2(45,45),ESM3(45,45),SF(9),EMM(9,9),
     >EMM1(45,45),GMM(3600000),MIND(18000),U(18000,12),
     >BD(12),ERR(12),IELEMM(99)

      XG = 0;  YG = 0
      EBS = 0; MAS = 0
      ESM2 = 0; ESM3 = 0
      SF = 0
      GSM = 0;  KIND = 0
      GMM = 0;  MIND = 0
      U = 0;  V = 0;  W = 0
      THETA = 0
      ERR = 0
      IELEMM = 0

      OPEN(7,FILE='FE_Input.txt')
      OPEN(8,FILE='FE_Output.txt')
	
      PI=4.0*ATAN(1.0)
      DGP(1)=-0.577350269189626
      DGP(2)=-DGP(1)
      GP(1)=-1.0
      GP(2)=-GP(1)
      WF(1)=1.0
      WF(2)=WF(1)

      XL = param(1)
      YL = param(2)
      RO = param(3)
      RX = param(4)
      RY = param(5)
      ALFA = param(6)
      T1 = param(7)
      T2 = param(8)
      WT = param(9)
      NXD = param(10)
      NYD = param(11)
      NBC(1) = param(12)
      NBC(2) = param(13)
      NBC(3) = param(14)
      NBC(4) = param(15) 
      NLAYER = param(16) 
      
      DO I = 1, M
         IF (X(I) .GT. 90.0 .OR. 
     >       X(I) .LT. -90.0) then
            CALL RANDOM(RAND)
            X(I) = (RAND - 0.5) * 180.0
         ENDIF
      ENDDO

      DO I= 1, M
      rm = mod(real(X(I)), 5.0)
      IF (rm == 0.0) then
         X(I) = X(I)
      ELSE
         IF (abs(X(I)) <= 5.0) then
            IF (rm .GE. 2.5) then
              X(I) = 5.0
            ELSE
              X(I) = 0.0
            ENDIF
         ELSE
            IF (X(I) >= 5.0) then
               IF (rm .GE. 2.5) then
                  X(I) = X(I) + (5.0 - rm)
               ELSE
                  X(I) = X(I) - rm
               ENDIF
            ELSE IF (X(I) <= -5.0) then
               IF (abs(rm) .GE. 2.5) then
                  X(I) = X(I) - (5.0 - abs(rm))
               ELSE
                  X(I) = X(I) + abs(rm)
               ENDIF
            ENDIF
         ENDIF
      ENDIF
      ENDDO

      DO I = 1, M
        X(I) = real(NINT(X(I)))
      ENDDO

      THETA(1)= X(1)
      THETA(2)= X(2)
      THETA(3)= X(3)
      THETA(4)= X(3)
      THETA(5)=THETA(4)
      THETA(6)=THETA(3)
      THETA(7)=THETA(2)
      THETA(8)=THETA(1)

      E1 = param(17)
      E2 = param(18)
      ANU1 = param(19)
      ANU2 = param(20)
      T = param(21)
      G12 = param(22)
      G13 = param(23)
      G23 = param(24)
      THS = param(25)
      ZS = param(26)
      NSBC = param(27)
      IF(NSBC.GT.0)THEN
      DO I = 1, NSBC
      NDOFSB(I) = param(27 + I)
      ENDDO
      ENDIF
      
      WT = param(28 + NSBC)    
      IEEL = param(29 + NSBC)
      DO I = 1, IEEL
         IELEMM(I) = param(29 + NSBC + I)
      ENDDO

				  

      CLOSE(7)

      NNODE=(NXD*2+1)*(NYD*2+1)
      NT=NNODE*5
      NBH=((NYD*2+1)*2+3)*5
      ALFA=ALFA*PI/180.0
      ALFA1=PI/2.0-ALFA
      DYL=YL/(FLOAT(NYD)*2.0)
      DXL=XL/(FLOAT(NXD)*2.0)
      DO 10 I=1,NXD*2+1
      DO 10 J=1,NYD*2+1
      XG((NYD*2+1)*(I-1)+J)=DXL*(I-1)+DYL*(J-1)*COS(ALFA1)
      YG((NYD*2+1)*(I-1)+J)=DYL*(J-1)*SIN(ALFA1)
10    CONTINUE

      NOD = 0
      DO 20 I=1,NXD
      DO 20 J=1,NYD
      IELM=NYD*(I-1)+J
      NOD(IELM,1)=(I-1)*2*(NYD*2+1)+(J-1)*2+1
      NOD(IELM,2)=NOD(IELM,1)+(NYD*2+1)
      NOD(IELM,3)=NOD(IELM,2)+(NYD*2+1)
      NOD(IELM,4)=NOD(IELM,3)+1
      NOD(IELM,5)=NOD(IELM,4)+1
      NOD(IELM,6)=NOD(IELM,5)-(NYD*2+1)
      NOD(IELM,7)=NOD(IELM,6)-(NYD*2+1)
      NOD(IELM,8)=NOD(IELM,7)-1
      NOD(IELM,9)=NOD(IELM,6)-1
20    CONTINUE

      DO 1000 IXD=1,NXD
      DO 1000 IYD=1,NYD
      IELM=(IXD-1)*NXD+IYD
      DO 15 I=1,45
      DO 15 J=1,45
      MAS(I,J)=0.0
      EMM1(I,J)=0.0
15    ESM(I,J)=0.0
      DO 11 I=1,9
      DO 11 J=1,9
11    EMM(I,J)=0.0
      I1=IELM/NYD
      I2=I1*NYD
      IF (I2.EQ.IELM) THEN
      ICOL=I1
      ELSE
      ICOL=I1+1
      ENDIF
      IROW=IELM-(ICOL-1)*NYD
      XC=(2*ICOL-1)*DXL
      DO 5 I=1,9
      II=NOD(IELM,I)
      X(I)=XG(II)
5     Y(I)=YG(II)
      DO 12 IG=1,2
      DO 12 JG=1,2
      ZI=DGP(IG)
      ETA=DGP(JG) 
      TXI=T1+(T2-T1)*(XC+DXL*ZI)/XL

        D = 0
      CALL RGD(E1,E2,ANU1,ANU2,T,THETA,NLAYER,D,G12,G13,G23,PI)
      CALL BBM(ZI,ETA,BB,X,Y,AJAC,C,ZS,RX,RY,SF)
      DO 40 I=1,45
      DO 40 J=1,8
      BTD(I,J)=0.0
      DO 40 K=1,8
40    BTD(I,J)=BTD(I,J)+BB(K,I)*D(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      BTDB(I,J)=0.0
      DO 50 K=1,8
50    BTDB(I,J)=BTDB(I,J)+BTD(I,K)*BB(K,J)
      DO 60 I=1,45
      DO 60 J=1,45
60    ESM(I,J)=ESM(I,J)+BTDB(I,J)*AJAC*WF(IG)*WF(JG)
      DO 400 I=1,9
      DO 400 J=1,9
400   EMM(I,J)=EMM(I,J)+SF(I)*SF(J)*RO*T*NLAYER*AJAC*WF(IG)*WF(JG)
        DO 401 I=1,9
        DO 401 J=1,9
        II=(I-1)*5
      JJ=(J-1)*5
      EMM1(II+1,JJ+1)=EMM(I,J)
        EMM1(II+2,JJ+2)=EMM(I,J)
      EMM1(II+3,JJ+3)=EMM(I,J)
        EMM1(II+4,JJ+4)=EMM(I,J)*((T*NLAYER)**2.0)/12.0
401     EMM1(II+5,JJ+5)=EMM(I,J)*((T*NLAYER)**2.0)/12.0
12    CONTINUE
      IF(IXD.EQ.1)THEN 
      CALL BDTRL(ESM,ALFA,ESM2)
      CALL ASSEM(ESM2,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF
      IF(IXD.EQ.NXD)THEN 
      CALL BDTRR(ESM,ALFA,ESM3)
      CALL ASSEM(ESM3,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF  
      IF(IXD.GT.1. AND. IXD.LT.NXD)THEN      
      CALL ASSEM(ESM,IELM,NOD,NBH,GSM)
      CALL ASSEM(EMM1,IELM,NOD,NBH,GMM)      
      ENDIF

1000    CONTINUE
      CALL CRUNCH(GSM,KIND,NBH,NT)
      CALL CRUNCH(GMM,MIND,NBH,NT)      
      K=((2*NYD+1)*NXD+NYD)*5+3      
      K=MIND(K)

      CALL LUMPM(MIND,GMM,WT,NXD,NYD)
      DO 111 I=1,NT
      II=KIND(I)
      IF(GSM(II) .EQ. 0.0) GSM(II)=100.0
111   CONTINUE
      CALL BDRY(NBC,NXD,NYD,KIND,GSM)
      IF(NSBC.GT.0)THEN
      DO 101 I=1,NSBC
      II=KIND(NDOFSB(I))
101   GSM(II)=GSM(II)*1.0E15
      ENDIF    

      CALL R8USIV(NT,GSM,KIND,GMM,MIND,NNN,NNN,U,V,W,BD,ERR,IER,8,12)
				H=T*FLOAT(NLAYER)				!APALAK Non-dimensional form
				DNOT=(E2*H**3.0)/(12.0*(1.0-ANU1*ANU2))
				AAAA=SQRT((RO*H)/DNOT)
c				write(*,*) 'multiplier=', AAAA
	write(8,*)'Fr',-BD(1)*AAAA,'@',THETA(1),THETA(2),THETA(3),THETA(4)
	

      DO I = 1, M
         X(I) = THETA(I)
      ENDDO
         
       F = -BD(1)*AAAA            
 
        RETURN                                     
        END

************************************************************************
      SUBROUTINE LUMPM(MIND,GMM,WT,NXD,NYD)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GMM(3600000),MIND(18000)
      K=((2*NYD+1)*NXD+NYD)*5+3      
      K=MIND(K)
      GMM(K)=GMM(K)+WT
      RETURN
      END           

************************************************************************
      SUBROUTINE MMAT9(GMM,RO,T,NLAYER,NXD,NYD,XL,YL,ALFA1)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GMM(3600000)
      AREA=XL*YL
      WT=AREA*RO*T*NLAYER/(4.0*NXD*NYD)
      DO 100 I=1,(2*NYD+1)
      K=I*5-2
      GMM(K)=WT/2.0
      IF(I.EQ.1.OR.I.EQ.(2*NYD+1))GMM(K)=GMM(K)/2.0
100   CONTINUE
      DO 400 J=1,NXD*2-1
      DO 200 I=1,(2*NYD+1)
      K=((2*NYD+1)*J*5)+I*5-2
      GMM(K)=WT
      IF(I.EQ.1.OR.I.EQ.(2*NYD+1))GMM(K)=GMM(K)/2.0
200   CONTINUE
400   CONTINUE
      KK=NXD*2*(2*NXD+1)
      DO 300 I=KK+1,KK+(2*NYD+1)
      K=I*5-2
      GMM(K)=WT/2
      IF(I.EQ.KK+1.OR.I.EQ.(KK+(2*NYD+1)))GMM(K)=GMM(K)/2.0
300   CONTINUE
      RETURN
      END           

************************************************************************
      SUBROUTINE BBM(ZI,ETA,BB,X,Y,AJAC,C,ZS,RX,RY,SF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION BB(8,45),X(9),Y(9),ANZ(9),ANE(9),AN(9),C(9),SF(9)
      AN(1)=(ETA*(ETA-1.0)*(ZI-1.0)*ZI)/4.0
      AN(2)=-(ZI*ZI-1.0)*ETA*(ETA-1.0)/2.0
      AN(3)=(ETA*(ETA-1.0)*(ZI+1.0)*ZI)/4.0
      AN(4)=-((ETA-1.0)*(ETA+1.0)*(ZI+1.0)*ZI)/2.0
      AN(5)=(ETA*(ETA+1.0)*(ZI+1.0)*ZI)/4.0
      AN(6)=-ETA*(ZI+1.0)*(ETA+1.0)*(ZI-1.0)/2.0
      AN(7)=(ETA*(ETA+1.0)*(ZI-1.0)*ZI)/4.0
      AN(8)=-((ETA-1.0)*(ETA+1.0)*(ZI-1.0)*ZI)/2.0
      AN(9)=(ZI+1.0)*(ZI-1.0)*(ETA-1.0)*(ETA+1.0)
      ANZ(1)=ETA*(ETA-1.0)*(2.0*ZI-1.0)/4.0
      ANZ(2)=-ZI*ETA*(ETA-1.0)
      ANZ(3)=ETA*(ETA-1.0)*(2.0*ZI+1.0)/4.0
      ANZ(4)=-(ETA-1.0)*(ETA+1.0)*(2.0*ZI+1.0)/2.0
      ANZ(5)=ETA*(ETA+1.0)*(2.0*ZI+1.0)/4.0
      ANZ(6)=-ETA*ZI*(ETA+1.0)
      ANZ(7)=ETA*(ETA+1.0)*(2.0*ZI-1.0)/4.0
      ANZ(8)=-(ETA-1.0)*(ETA+1.0)*(2.0*ZI-1.0)/2.0
      ANZ(9)=2.0*ZI*(ETA-1.0)*(ETA+1.0)
      ANE(1)=ZI*(ZI-1.0)*(2.0*ETA-1.0)/4.0
      ANE(2)=-(ZI-1.0)*(ZI+1.0)*(2.0*ETA-1.0)/2.0
      ANE(3)=ZI*(ZI+1.0)*(2.0*ETA-1.0)/4.0
      ANE(4)=-ZI*ETA*(ZI+1.0)
      ANE(5)=ZI*(ZI+1.0)*(2.0*ETA+1.0)/4.0
      ANE(6)=-(ZI+1.0)*(ZI-1.0)*(2.0*ETA+1.0)/2.0
      ANE(7)=ZI*(ZI-1.0)*(2.0*ETA+1.0)/4.0
      ANE(8)=-ZI*ETA*(ZI-1.0)
      ANE(9)=2.0*ETA*(ZI+1.0)*(ZI-1.0)
      DXDZ=0.0
      DXDE=0.0
      DYDZ=0.0
      DYDE=0.0
      DO 20 I=1,9
      DXDZ=DXDZ+ANZ(I)*X(I)
      DXDE=DXDE+ANE(I)*X(I)
      DYDZ=DYDZ+ANZ(I)*Y(I)
20    DYDE=DYDE+ANE(I)*Y(I)
      AJAC=DXDZ*DYDE-DXDE*DYDZ
      DZDX=DYDE/AJAC
      DEDX=-DYDZ/AJAC
      DZDY=-DXDE/AJAC
      DEDY=DXDZ/AJAC
      DO 10 I=1,9
      BB(1,(I-1)*5+1)=ANZ(I)*DZDX+ANE(I)*DEDX
      BB(1,(I-1)*5+2)=0.0
      BB(1,(I-1)*5+3)=0.0-AN(I)*RX
      BB(1,(I-1)*5+4)=0.0
      BB(1,(I-1)*5+5)=0.0
      BB(2,(I-1)*5+1)=0.0
      BB(2,(I-1)*5+2)=ANZ(I)*DZDY+ANE(I)*DEDY
      BB(2,(I-1)*5+3)=0.0-AN(I)*RY
      BB(2,(I-1)*5+4)=0.0
      BB(2,(I-1)*5+5)=0.0
      BB(3,(I-1)*5+1)=ANZ(I)*DZDY+ANE(I)*DEDY
      BB(3,(I-1)*5+2)=ANZ(I)*DZDX+ANE(I)*DEDX
      BB(3,(I-1)*5+3)=0.0
      BB(3,(I-1)*5+4)=0.0
      BB(3,(I-1)*5+5)=0.0
      BB(4,(I-1)*5+4)=-(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(4,(I-1)*5+3)=0.0
      BB(4,(I-1)*5+5)=0.0
      BB(4,(I-1)*5+1)=0.0
      BB(4,(I-1)*5+2)=0.0
      BB(5,(I-1)*5+1)=0.0
      BB(5,(I-1)*5+2)=0.0
      BB(5,(I-1)*5+3)=0.0
      BB(5,(I-1)*5+4)=0.0
      BB(5,(I-1)*5+5)=-(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(6,(I-1)*5+1)=0.0
      BB(6,(I-1)*5+2)=0.0
      BB(6,(I-1)*5+3)=0.0
      BB(6,(I-1)*5+4)=-(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(6,(I-1)*5+5)=-(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(7,(I-1)*5+3)=(ANZ(I)*DZDX+ANE(I)*DEDX)
      BB(7,(I-1)*5+4)=-AN(I)
      BB(7,(I-1)*5+5)=0.0
      BB(7,(I-1)*5+1)=0.0
      BB(7,(I-1)*5+2)=0.0
      BB(8,(I-1)*5+1)=0.0
      BB(8,(I-1)*5+2)=0.0
      BB(8,(I-1)*5+3)=(ANZ(I)*DZDY+ANE(I)*DEDY)
      BB(8,(I-1)*5+4)=0.0
      BB(8,(I-1)*5+5)=-AN(I)
      C(I)=AN(I)
10    CONTINUE
      DO 1 I=1,9
1     SF(I)=0.0      
      DO 2 I=1,9
2     SF(I)=AN(I)      
      RETURN
      END
**************************SUBROUTINE ASSEM*****************************
      SUBROUTINE ASSEM(ESTIF,IMEM,NOD,NBH,GSTIF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSTIF(3600000),ESTIF(45,45),NOD(420,9)
      NP=5
      DO 55 II=1,9
      IG=(NOD(IMEM,II)-1)*NP
      IL=(II-1)*NP
      DO 55 I=1,NP
      MMI=IG+I
      MMM=MMI-1
      IMI=IL+I
      DO 55 JJ=1,9
      JG=(NOD(IMEM,JJ)-1)*NP
      JL=(JJ-1)*NP
      DO 55 J=1,NP
      NNJ=JG+J
      JNJ=JL+J
      IF(NNJ.GT.MMI)GO TO 55
      IF(MMI-NBH)35,35,40
   35 KJJ=MMM*(MMM+1)/2+NNJ
      KKJ=KJJ
      GO TO 45
   40 KKJ=NBH*(NBH+1)/2
      LROW=(MMM-NBH+1)*NBH+NNJ-MMI
      KKJ=KKJ+LROW
   45 CONTINUE
      GSTIF(KKJ)=GSTIF(KKJ)+ESTIF(IMI,JNJ)
   55 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*CRUNCH******************************
      SUBROUTINE CRUNCH(GSTIF,KIND,NBH,NPT)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION AK(8500),GSTIF(3600000),KIND(18000)
      IST=1
      IEND=0
      DO 10 JJ=1,NBH
      I=(JJ*(JJ-1))/2
      DO 2 II=1,JJ
      AK(II)=GSTIF(I+II)
 2    CONTINUE
      CALL SEARCH(AK,JJ,IST,IEND,GSTIF)
      KIND(JJ)=IEND
   10 CONTINUE
      DO 20 JJ=NBH+1,NPT
      I=I+NBH
      DO 4 II=1,NBH
      AK(II)=GSTIF(I+II)
 4    CONTINUE
      CALL SEARCH(AK,NBH,IST,IEND,GSTIF)
      KIND(JJ)=IEND
   20 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*SEARCH******************************
      SUBROUTINE SEARCH(AK,NB,IST,IEND,GSTIF)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION AK(8500),GSTIF(3600000)
      DO 20 II=1,NB
      IF(AK(II))10,20,10
   10 IBL=II
      GO TO 30
   20 CONTINUE
      IBL=NB
   30 CONTINUE
      ICOUNT=NB-IBL+1
      IEND=IEND+ICOUNT
      DO 40 II=IST,IEND
      JJ=II-IST+IBL
      GSTIF(II)=AK(JJ)
   40 CONTINUE
      IST=IST+ICOUNT
      RETURN
      END
**************************SUBROUTINE DECOM****************************
      SUBROUTINE DECOM(IER,GSM,LD,NPT)
**    DECOMPOSES A SYMMETRIC MATRIX INTO CHOLESKY FACTORS   **
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSM(3600000),LD(18000)
      N=NPT
      XCM=1.0
      GSM(1)=SQRT(GSM(1))
      DO 1 I=2,N
      IQ=LD(I)-I
      M1=1+LD(I-1)-IQ
      DO 2 J=M1,I
      NN=0
      EL=GSM(J+IQ)
      IF(J-1)10,2,10
   10 CONTINUE
      KK=LD(J)-J
      NN=1+LD(J-1)-KK
      NN=MAX0(NN,M1)
      IF(NN-J)15,2,15
   15 CONTINUE
      J1=J-1
      DO 3 K=NN,J1
    3 EL=EL-GSM(IQ+K)*GSM(KK+K)
    2 GSM(J+IQ)=EL/GSM(LD(J))
      IF(EL .LE. 0)GO TO 5
      XC=1.0/GSM(I+IQ)
      IF(XC-XCM)1,20,20
   20 CONTINUE
      XCM=XC
      JCM=I
    1 GSM(LD(I))=SQRT(EL)
      ICM=INT(DLOG10(XCM))+1
      IER=2
      GO TO 6
    5 IER=3
      N=-N
c      WRITE(8,*)'ERROR***   STIFFNESS MATRIX NOT POSITIVE DEFINITE'
    6 RETURN
      END

      SUBROUTINE RGD(E1,E2,ANU1,ANU2,T,THETA,NLAYER,D,G12,G13,G23,PI)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION THETA(20),D(8,8),QB(3,3),SB(2,2)
      Q11=E1/(1.0-ANU1*ANU2)
      Q12=ANU1*E2/(1.0-ANU1*ANU2)
      Q22=E2/(1.0-ANU1*ANU2)
      Q33=G12
      DO 501 I=1,8
      DO 501 J=1,8
501   D(I,J)=0.0
      DO 500 ILAYER=1,NLAYER
      TH=THETA(ILAYER)
      TH=TH*PI/180.0
      ST=SIN(TH)
      CT=COS(TH)
      QB(1,1)=Q11*(CT**4)+2.0*(Q12+2.0*Q33)*(CT*ST)**2+Q22*(ST**4)
      QB(1,2)=(Q11+Q22-4.0*Q33)*(CT*ST)**2+Q12*(ST**4+CT**4)
      QB(2,2)=Q11*(ST**4)+2.0*(Q12+2.0*Q33)*(CT*ST)**2+Q22*(CT**4)
      QB(1,3)=(Q11-Q12-2.0*Q33)*ST*(CT**3)+(Q12-Q22+2.0*Q33)*
     >(ST**3)*CT
      QB(2,3)=(Q11-Q12-2.0*Q33)*CT*(ST**3)+(Q12-Q22+2.0*Q33)*
     >ST*(CT**3)
      QB(3,3)=(Q11+Q22-2.0*Q12-2.0*Q33)*(ST*CT)**2+Q33*(ST**4+CT**4)
      QB(2,1)=QB(1,2)
      QB(3,1)=QB(1,3)
      QB(3,2)=QB(2,3)
      SB(1,1)=G13*(CT**2)+G23*(ST**2)
      SB(1,2)=G13*CT*ST-G23*ST*CT
      SB(2,1)=SB(1,2)
      SB(2,2)=G13*(ST**2)+G23*(CT**2)
      H=T*FLOAT(NLAYER)
      H1=H/2.0
      Z1=-H1+(ILAYER-1)*T
      Z2=Z1+T
      DO 502 I=1,3
      DO 502 J=1,3
      D(I,J)=D(I,J)+QB(I,J)*T
      D(I,J+3)=D(I,J+3)+QB(I,J)*(Z2**2-Z1**2)/2.0
      D(I+3,J)=D(I+3,J)+QB(I,J)*(Z2**2-Z1**2)/2.0
      D(I+3,J+3)=D(I+3,J+3)+QB(I,J)*(Z2**3-Z1**3)/3.0
502   CONTINUE
      DO 503 I=1,2
      DO 503 J=1,2
      D(I+6,J+6)=D(I+6,J+6)+SB(I,J)*T/1.2
503   CONTINUE
500   CONTINUE       
      RETURN
      END
***********************************************************************
      SUBROUTINE BDRY(NBC,NXD,NYD,KIND,GSM)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION GSM(3600000),KIND(18000),NBC(4),INBD12(5,4),INBD34(5,4)
      DATA INBD12/1,1,1,0,1, 1,1,1,1,1,  0,0,0,0,0, 1,0,0,1,0/ 
      DATA INBD34/1,1,1,1,0, 1,1,1,1,1,  0,0,0,0,0, 0,1,0,0,1/ 
C      DATA INBD12/1,0,1,0,1, 1,1,1,1,1,  0,0,0,0,0, 1,0,0,1,0/ 
C      DATA INBD34/0,1,1,1,0, 1,1,1,1,1,  0,0,0,0,0, 0,1,0,0,1/ 
c      DATA INBD12/1,1,0,1,1,0, 1,1,1,1,1,1,  0,0,0,0,0,0, 0,0,1,1,0,1/ 
c      DATA INBD34/1,0,1,1,0,1, 1,1,1,1,1,1,  0,0,0,0,0,0, 0,1,0,1,1,0/ 
      NY=NYD*2+1
      NN=NY*NXD*10
      DO 10 K=1,2
      NC=NBC(K)
      DO 10 I=1,5
      IF(INBD12(I,NC).GT.0)THEN
      DO 20 J=1,NY
      II=(J-1)*5+I+(K-1)*NN
      III=KIND(II)
20    GSM(III)=GSM(III)*1.0E15
      ENDIF
10    CONTINUE
      DO 30 K=1,2
      NC=NBC(K+2)
      DO 30 I=1,5
      IF(INBD34(I,NC).GT.0)THEN
      DO 40 J=1,NXD*2+1
      II=(J-1)*NY*5+I+(K-1)*(NY-1)*5
      III=KIND(II)
40    GSM(III)=GSM(III)*1.0E15
      ENDIF
30    CONTINUE
      RETURN
      END

**************************SUBROUTINE
*R8USIV******************************
      SUBROUTINE R8USIV(N,L,LD,G,GD,NK,NA,U,V,W,BD,ERR,IER,NRQD,M)
C     LOWEST EIGENVALUES AND EIGENVECTORS
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DOUBLE PRECISION L(NK)
      DIMENSION G(NA),U(18000,M),V(18000,M),W(18000,M),BD(M),ERR(M)
      INTEGER GD(N),LD(N)
C     DATA NOI,TOLVEC,GES,IRENT,LET,LOCK,INT/40,1.E-04,0.,0,0,1,1/
C       N = No. of equations / d.o.f.     NRQD = No.of frequency
C       required
C       M = N + 50% of N (acts as buffer for error)
C       BD= vector containing frequencies  ERR = vector containg errors
C       L = overall stIFfness matrix        LD = index of diagonals of L
C       G = overall mass matrix             GD = index of diagonals of G
C       W = Eigen Vectors (similarly, U,V required for internal
C       iterations)
C                        WRITE(8,*)'R8USIV Subroutine'
C                        WRITE(8,12)(I,LD(I),L(LD(I)),I=1,N)
C12                      FORMAT((1x,3(i2,2x,i4,2x,F10.3,5x)))
      NOI=100
      TOLVEC= 1.0E-4
      GES=0.0
      IRENT=0
      LET=0
      LOCK=1
      INT=1
      CALL R8URED(L,LD,NK,N,IER)
      IF(N .LT. 0)THEN
        WRITE(*,*)'N < 0.'
        RETURN              !  N = -N 
      ENDIF
      IF(IRENT .EQ. 2)CALL R8UPRE(W,U,L,LD,NK,M,N,1,IRENT)
      CALL R8URAN(U,N,M,IRENT,GES)
      CALL R8UORT(U,N,M,1)
   50 CALL R8UBAC(U,V,L,LD,NK,N,M,LOCK)
      CALL R8UPRE(V,W,G,GD,NA,N,M,LOCK,0)
      CALL R8UFOR(W,V,L,LD,NK,N,M,LOCK)
      CALL R8UDEC(U,V,W,BD,N,M,LOCK,TOLVEC)
      CALL R8URAN(W,N,M,IRENT,GES)
      CALL R8UORT(W,N,M,LOCK)
      CALL R8UERR(U,W,BD,ERR,N,M,NRQD,LOCK,TOLVEC,LET)
      DO 20 I=1,N
      DO 20 J=LOCK,M
   20 U(I,J)=W(I,J)
      IF(LET-1)15,10,15
   15 CONTINUE
      IF(NOI-INT)11,16,16
   16 CONTINUE
      INT=INT+1
      GO TO 50
   10 IER=0
      GO TO 120
   11 IER=1
  120 CALL R8UBAC(U,W,L,LD,NK,N,M,1)
      DO 121 J=1,M
      EL=0.0
      IF(BD(J) .LE. 0.0) GO TO 140
C       WRITE(*,*)BD(J)
      IF(J .LE. NRQD) BD(J)=1./SQRT(BD(J))
  140 CONTINUE
      DO 122 I=1,N
      IF(ABS(W(I,J))-EL)130,130,125
  125 CONTINUE
      EL=ABS(W(I,J))
  130 CONTINUE
  122 CONTINUE
      IF (EL .EQ. 0.) GO TO 150
      EL=1./EL
      DO 123 I=1,N
  123 W(I,J)=W(I,J)*EL
  121 CONTINUE
  150 CONTINUE
      IF(IER.EQ.1)THEN
c     WRITE(8,*)' NO OF ITERATION HAS BEEN EXCEEDED THE MAX. VALUE'
      STOP
      ENDIF
      RETURN
      END
**************************SUBROUTINE
*R8URED******************************
      SUBROUTINE R8URED(L,LD,NK,N,IER)
**    DECOMPOSES A SYMMETRIC MATRIX INTO CHOLESKY FACTORS   **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NK)
      INTEGER Q,LD(N)
      XCM=1.0
      L(1)=SQRT(L(1))
      DO 1 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 2 J=M1,I
      NN=0
      EL=L(J+Q)
      IF(J-1)10,2,10
   10 CONTINUE
      KK=LD(J)-J
      NN=1+LD(J-1)-KK
      NN=MAX0(NN,M1)
      IF(NN-J)15,2,15
   15 CONTINUE
      J1=J-1
      DO 3 K=NN,J1
    3 EL=EL-L(Q+K)*L(KK+K)
    2 L(J+Q)=EL/L(LD(J))
      IF(EL .LE. 0)GO TO 5
      XC=1./L(I+Q)
      IF(XC-XCM)1,20,20
   20 CONTINUE
      XCM=XC
    1 L(LD(I))=SQRT(EL)
      IER=2
      GO TO 6
    5 IER=3
      N=-N
c      WRITE(8,*)'ERROR***   STIFFNESS MATRIX NOT POSITIVE DEFINITE'
c      WRITE(8,*)I,J
    6 RETURN
      END
**************************SUBROUTINE
*R8UPRE******************************
      SUBROUTINE R8UPRE(U,V,L,LD,NA,N,M,LOCK,IRENT)
**    PERFORMS PREMULTIPLICATION V=AU       **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NA),U(18000,M),V(18000,M),LK
      INTEGER Q,LD(N)
      DO 1 I=1,N
      LK=L(LD(I))
      DO 1 K=LOCK,M
    1 V(I,K)=U(I,K)*LK
      DO 8 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 8 K=LOCK,M
      IF(M1-I)10,8,10
   10 CONTINUE
      IF(IRENT-2)15,6,15
   15 CONTINUE
      I1=I-1
      DO 5 J=M1,I1
    5 V(I,K)=V(I,K)+L(J+Q)*U(J,K)
    6 CONTINUE
      DO 4 J=M1,I1
      V(J,K)=V(J,K)+L(J+Q)*U(I,K)
    4 CONTINUE
    8 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*R8URAN******************************
      SUBROUTINE R8URAN(U,N,M,IRENT,GES)
**    INPUTS RANDOM NUMBERS INTO U    **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M)
      K=1
      IF(IRENT .NE. 0)K=M
      IRENT=1
      DO 1 I=1,N
      DO 1 J=K,M
      IF(GES .EQ. 0.0)GES=0.31415926
      Y=GES*GES
    2 Y=Y*10.0
      IF(Y-1.0)2,5,5
    5 CONTINUE
      NZ=Y
      Y=Y-NZ
      U(I,J)=Y
    1 GES=Y
      RETURN
      END
**************************SUBROUTINE
*R8UORT******************************
      SUBROUTINE R8UORT(W,N,M,LOCK)
**    ORTHONORMALISES VECTORS IN W BY  SCHMIDT PROCESS    **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION W(18000,M)
      DO 1 I=LOCK,M
      DO 1 J=1,I
      EL=0.0
      DO 4 K=1,N
    4 EL=EL+W(K,J)*W(K,I)
      IF(I-J)10,5,10
   10 CONTINUE
      DO 6 K=1,N
    6 W(K,I)=W(K,I)-EL*W(K,J)
      GO TO 1
    5 D=1.0/SQRT(EL)
      DO 3 K=1,N
      W(K,I)=D*W(K,I)
    3 CONTINUE
    1 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*R8UBAC******************************
      SUBROUTINE R8UBAC(U,V,L,LD,NK,N,M,LOCK)
**    SOLVES LT*V=U BY BACK SUBSTITUTION     **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NK),U(18000,M),V(18000,M)
      INTEGER Q,LD(N)
      DO 20 K=LOCK,M
      DO 20 I=1,N
   20 V(I,K)=U(I,K)/L(LD(I))
      DO 22 IT=2,N
      I=N+2-IT
      I1=I-1
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      IF(M1-I)10,22,10
   10 CONTINUE
      DO 21 J=M1,I1
      DO 21 K=LOCK,M
      V(J,K)=V(J,K)-L(J+Q)*V(I,K)/L(LD(J))
   21 CONTINUE
   22 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*R8UFOR******************************
      SUBROUTINE R8UFOR(U,V,L,LD,NK,N,M,LOCK)
**    SOLVES LV=U BY FORWARD SUBSTITUTION      **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
        DOUBLE PRECISION L(NK)
      DIMENSION U(18000,M),V(18000,M)
      INTEGER LD(N),Q
      DO 12 K=LOCK,M
   12 V(1,K)=U(1,K)/L(1)
      DO 13 I=2,N
      Q=LD(I)-I
      M1=1+LD(I-1)-Q
      DO 13 K=LOCK,M
      EL=0.0
      IF(M1-I)10,13,10
   10 CONTINUE
      I1=I-1
      DO 14 J=M1,I1
   14 EL=EL+L(J+Q)*V(J,K)
   13 V(I,K)=(U(I,K)-EL)/L(LD(I))
      RETURN
      END
**************************SUBROUTINE
*R8UDEC******************************
      SUBROUTINE R8UDEC(U,V,W,BD,N,M,LOCK,TOLVEC)
**    SORTS VECTORS IN U,V IN ASCENDING ORDER OF EIGENVALUES    **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M),V(18000,M),W(18000,M),BD(M)
C     THIS SECTION CALCULATES THE EIGENVALUES
      DO 1 J=LOCK,M
      EL=0.0
      DO 2 I=1,N
    2 EL=EL+U(I,J)*V(I,J)
    1 BD(J)=EL
C     THIS SECTION TESTS THAT THE EIGEN VALUES ARE IN
C     DECENDING ORDER AND IF NOT SORTS THEM
      LOC1=LOCK+1
      DO 3 J=LOC1,M
      I=J
    4 K=I-1
      PQ=ABS(BD(K))-ABS(BD(I))
      IF(PQ)20,20,3
   20 CONTINUE
      EL=BD(I)
      BD(I)=BD(K)
      BD(K)=EL
      DO 5 II=1,N
      EL=U(II,I)
      EL1=V(II,I)
      U(II,I)=U(II,K)
      V(II,I)=V(II,K)
      U(II,K)=EL
      V(II,K)=EL1
    5 CONTINUE
      I=I-1
      KKL=I-1-LOCK
      IF(KKL)3,3,4
    3 CONTINUE
C     THIS SECTION CALCULATES THE INTERACTION BETWEEN
C     THE ITERATION VECTORS AND DECOUPLE THEM
   39 DO 6 I=1,N
      DO 6 J=LOCK,M
    6 W(I,J)=V(I,J)
      DO 8 I=LOCK,M
      I1=I-1
      IF(I-1)25,8,25
   25 CONTINUE
      DO 7 J=LOCK,I1
      EL=0.0
      DO 9 K=1,N
    9 EL=EL+U(K,I)*V(K,J)
      EL=-2.*EL
      Q=BD(I)-BD(J)
      IF(ABS(Q/BD(J))-TOLVEC)30,30,10
   30 CONTINUE
      IF(ABS(EL/BD(J))-TOLVEC)40,40,10
   40 CONTINUE
      EL=0.0
      GO TO 7
   10 ELL=SQRT(Q*Q+4.*EL*EL)
      IF(Q .LT. 0.0)ELL=-ELL
      EL=EL/(Q+ELL)
      DO 13 K=1,N
      W(K,I)=W(K,I)-EL*V(K,J)
   13 W(K,J)=W(K,J)+EL*V(K,I)
    7 CONTINUE
    8 CONTINUE
      RETURN
      END
**************************SUBROUTINE
*R8UERR******************************
      SUBROUTINE R8UERR(U,W,BD,ERR,N,M,NRQD,LOCK,TOLVEC,LET)
**    ESTIMATES ERRORS IN COMPUTING EIGENVECTORS    **
        IMPLICIT DOUBLE PRECISION(A-H,O-Z)
      DIMENSION U(18000,M),W(18000,M),BD(M),ERR(M)
      AN=N
      DO 2 J=LOCK,M
      ER=0.0
      IF(BD(J))6,6,50
   50 CONTINUE
      DO 1 I=1,N
      EL=U(I,J)-W(I,J)
    1 ER=ER+EL*EL
      GO TO 2
    6 DO 8 I=1,N
      EL=U(I,J)+W(I,J)
    8 ER=ER+EL*EL
    2 ERR(J)=SQRT(ER/AN)
    5 IF(TOLVEC-ERR(LOCK))4,3,3
    3 ERR(LOCK)=-ERR(LOCK)
      LOCK=LOCK+1
      IF(NRQD-LOCK)10,5,5
   10 CONTINUE
      LET=1
    4 RETURN
      END
*********************************************************************
      SUBROUTINE BDTRL(ESM,ALFA,ESM2)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z) 
      DIMENSION ESM(45,45),T(45,45),T1(5,5),TK(45,45),ESM2(45,45)
      CA=COS(ALFA)
      SA=SIN(ALFA)
      DO 10 I=1,5
      DO 10 J=1,5
10    T1(I,J)=0.0
      T1(1,1)=CA
      T1(1,2)=-SA
      T1(2,1)=SA
      T1(2,2)=CA
      T1(3,3)=1.0
      T1(4,4)=CA
      T1(4,5)=-SA
      T1(5,4)=SA
      T1(5,5)=CA
      DO 20 I=1,45
      DO 20 J=1,45
      IF(I.EQ.J)THEN
      T(I,J)=1.0
      ELSE
      T(I,J)=0.0
      ENDIF
20    CONTINUE
      DO 30 I=1,5
      DO 30 J=1,5
30    T(I,J)=T1(I,J)
      DO 31 II=7,8
      DO 31 I=1,5
      DO 31 J=1,5
      IG=(II-1)*5+I
      JG=(II-1)*5+J
31    T(IG,JG)=T1(I,J)
      DO 40 I=1,45
      DO 40 J=1,45
      TK(I,J)=0.0
      DO 40 K=1,45
40    TK(I,J)=TK(I,J)+T(I,K)*ESM(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      ESM2(I,J)=0.0
      DO 50 K=1,45
50    ESM2(I,J)=ESM2(I,J)+TK(I,K)*T(J,K)
      RETURN
      END
*********************************************************************
      SUBROUTINE BDTRR(ESM,ALFA,ESM3)
      IMPLICIT DOUBLE PRECISION(A-H,O-Z) 
      DIMENSION ESM(45,45),T(45,45),T1(5,5),TKK(45,45),ESM3(45,45)
      CA=COS(ALFA)
      SA=SIN(ALFA)
      DO 10 I=1,5
      DO 10 J=1,5
10    T1(I,J)=0.0
      T1(1,1)=CA
      T1(1,2)=-SA
      T1(2,1)=SA
      T1(2,2)=CA
      T1(3,3)=1.0
      T1(4,4)=CA
      T1(4,5)=-SA
      T1(5,4)=SA
      T1(5,5)=CA
      DO 20 I=1,45
      DO 20 J=1,45
      IF(I.EQ.J)THEN
      T(I,J)=1.0
      ELSE
      T(I,J)=0.0
      ENDIF
20    CONTINUE
      DO 331 II=3,5
      DO 331 I=1,5
      DO 331 J=1,5
      IG=(II-1)*5+I
      JG=(II-1)*5+J
331    T(IG,JG)=T1(I,J)
      DO 40 I=1,45
      DO 40 J=1,45
      TKK(I,J)=0.0
      DO 40 K=1,45
40    TKK(I,J)=TKK(I,J)+T(I,K)*ESM(K,J)
      DO 50 I=1,45
      DO 50 J=1,45
      ESM3(I,J)=0.0
      DO 50 K=1,45
50    ESM3(I,J)=ESM3(I,J)+TKK(I,K)*T(J,K)
      RETURN
      END

