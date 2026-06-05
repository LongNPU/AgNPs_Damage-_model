      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,KSTEP,KINC)
C  VALIDATION FOR SAC305 at 25C under the strain rate:0.3%
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3)
C    LOCAL ARRAYS（本地数组）
C ----------------------------------------------------------------
C    EELAS - ELASTIC STRAINS（弹性应变）
C    EPLAS - CREEP STRAINS（蠕变）
C    ALPHA - SHIFT TENSOR（背应力）
C    FLOW - PLASTIC FLOW DIRECTIONS（塑性流动方向）
C
      DIMENSION EELAS(6), EPLAS(6), ALPHA(6), FLOW(6),DPSTRAN(6),
     1     ESTRESS(6),OLDS(6),ESTRAN(6),DALPHA(6)
C
      PARAMETER(ZERO=0.D0, ONE=1.D0, TWO=2.D0, THREE=3.D0, SIX=6.D0,
     1 ENUMAX=.4999D0, FOUR=4.D0, COF_H=0.52D0, RR_0=2.D0, RR_L=5.D0,
     2 AA=17000.D0, DD=12.D0, QQ=45809.D0, RT=8.314D0, AP=0.1D0,
     3 EE=1.95D0, GAMA=50.D0, RMTU=1.42D0,OMIG=0.009D0, STEMP=298.D0,
     4TRIN_CR=0.01D0,TRIN_TH=0.005D0,ALPH=0.2635D0,WW=0.0459D0,
     5DENSITY=7500.D0, D_CR=0.4D0,BB=0.009D0,BR=42.D0)
C
C ----------------------------------------------------------------
C    UMAT FOR ISOTROPIC PLASTICITY-CREEP
C    WITH KINEMATIC HARDENING - CANNOT BE USED FOR PLANE STRESS（UMAT用
C     于带有运动硬化的各向同性塑性蠕变材料，不适用于平面应力情况。）
C ----------------------------------------------------------------
C   PROPS(1) - E（弹性模量）
C   PROPS(2) - NU（泊松比）
C  ELASTIC PROPERTIES（弹性特性）
C
C     EMOD=-47.31*TEMP+13290
      DAMAGE=STATEV(30)
      DEV=STATEV(31)
      SV=STATEV(32)
      DEQPL=STATEV(23)
      DEEQ=STATEV(20)
C     RMTU=334.D0*EXP(-(TEMP+273.D0/123.D0))+75.D0
C     DD=334.D0+1.2D0*(TEMP+273.D0)+7.33D0*(TEMP+273.D0)**2*0.0001D0
      EMOD=PROPS(1)
      ENU=MIN(PROPS(2), ENUMAX)
      EBULK3=EMOD/(ONE-TWO*ENU)
      EG2=EMOD/(ONE+ENU)
      EG=EG2/TWO
      EG3=THREE*EG
      ELAM=(EBULK3-EG2)/THREE
      HALF=THREE/TWO
C         
C   set initial backstress（设置初始背应力）
C
      DO K1=1,NTENS
         DO K2=1,NTENS
           DDSDDE(K2, K1)=ZERO
         END DO
      END DO
      
C  ELASTIC STIFFNESS（弹性刚度）
      DO K1=1, NDI
        DO K2=1, NDI
          DDSDDE(K2, K1)=ELAM
        END DO
        DDSDDE(K1, K1)=(EG2+ELAM)
      END DO
      DO K1=NDI+1, NTENS
        DDSDDE(K1, K1)=EG
      END DO
C
C      RECOVER ELASTIC STRAIN, PLASTIC STRAIN AND SHIFT TENSOR AND ROTATE（恢复弹性应变、塑性应变和位移张量并旋转）
C      NOTE: USE CODE 1 FOR (TENSOR) STRESS, CODE 2 FOR (ENGINEERING) STRAIN（注：使用CODE 1表示（张量）应力，CODE 2表示（工程）应变）
C
       CALL ROTSIG(STATEV( 1), DROT, EELAS, 2, NDI, NSHR)
       CALL ROTSIG(STATEV( NTENS+1), DROT, EPLAS, 2, NDI, NSHR)
       CALL ROTSIG(STATEV(2*NTENS+1), DROT, ALPHA, 1, NDI, NSHR)
C
C   SAVE STRESS AND PLASTIC STRAINS AND(保存应力和塑性应变)
C   CALCULATE PREDICTOR STRESS AND ELASTIC STRAIN（计算预测应力弹性应变）   
C
      DO K1=1, NTENS
         OLDS(K1)=STRESS(K1)
         EELAS(K1)=STATEV(K1)
        EPLAS(K1)=STATEV(K1+NTENS)
        ALPHA(K1)=STATEV(K1+2*NTENS)       
        EELAS(K1)=EELAS(K1)+DSTRAN(K1)   
      END DO
      DO K1=1, NTENS           
          DO K2=1, NTENS
          STRESS(K2)=STRESS(K2)+ONE*DDSDDE(K2, K1)*DSTRAN(K1)
          END DO
       END DO 
C       
       DEV=(STRESS(1)+STRESS(2)+STRESS(3))/THREE
C     
C          
       SMISES=(STRESS(1)-ALPHA(1)-STRESS(2)+
     1  ALPHA(2))**2
     1  +(STRESS(2)-ALPHA(2)-STRESS(3)+
     3 ALPHA(3))**2
     2  +(STRESS(3)-ALPHA(3)-STRESS(1)+
     4 ALPHA(1))**2
C     
       DO K1=NDI+1,NTENS
          SMISES=SMISES+SIX*(STRESS(K1)-ALPHA(K1))**2
       END DO
       SMISES=SQRT(SMISES/TWO)
       RR=STATEV(19)
       SV=SMISES*(ONE/(ONE-DAMAGE))-RR
C    DD值仅用于-40~125℃，应变率1e-4/s.另外125℃下，1e-3/s也可用。其他条件不可用此本构模型
C       DD=13.39D0-0.109D0*TEMP+2.16D0*10.D0**(-4)*TEMP**TWO
C
       IF(SV.GT.ZERO) THEN
         DO K1=1,NDI
         FLOW(K1)=(STRESS(K1)-ALPHA(K1)-DEV)/SMISES
         END DO
         DO K1=NDI+1,NTENS
         FLOW(K1)=(STRESS(K1)-ALPHA(K1))/SMISES
         END DO
C      
        GG_1=SQRT((DSTRAN(1)**2+DSTRAN(2)**2+DSTRAN(3)**2
     1       +TWO*DSTRAN(4)**2+TWO*DSTRAN(5)**2+
     2        TWO*DSTRAN(6)**2)*(ONE/HALF)) 
        GG=GG_1/DTIME 
C       GG=DSTRAN(1)/DTIME 
C	     	 
        DEQPL=AA*SQRT(HALF)*(SV/DD)**EE*EXP(-QQ/(RT*(TEMP+273.0)))*
     1        EXP(BB*(SV/DD)**(EE+1))  
C     
      ELSE DEQPL=ZERO
      ENDIF
C            
        DO K1=1,NTENS
        DPSTRAN(K1)=FLOW(K1)*DEQPL*DTIME
        END DO
        DO K1=1,NDI     
          EPLAS(K1)=EPLAS(K1)+DPSTRAN(K1)
          EELAS(K1)=EELAS(K1)-DPSTRAN(K1)  
        END DO  
C         
C           
        DO K1=NDI+1,NTENS
           EELAS(K1)=EELAS(K1)-TWO*DPSTRAN(K1)
           EPLAS(K1)=EPLAS(K1)+TWO*DPSTRAN(K1)
      END DO 
C       
C    
      DO K1=1,NTENS
      ALPHA(K1)=ALPHA(K1)+(RMTU*FLOW(K1)*(ONE-DAMAGE)*DEQPL-
     1     OMIG*ALPHA(K1))*DTIME
      END DO  
      DO K1=1,NTENS  
         DO K2=1,NTENS        
           STRESS(K2)=STRESS(K2)-DDSDDE(K2, K1)*DPSTRAN(K1)
        END DO              
      END DO      
      WT=STATEV(25)
C
C
       EINEQ=SQRT((DPSTRAN(1)**2+DPSTRAN(2)**2+DPSTRAN(3)**2
     1      +TWO*DPSTRAN(4)**2+TWO*DPSTRAN(5)**2+
     2         TWO*DPSTRAN(6)**2)*(ONE/HALF))
        IF(DEV.GE.ZERO.AND.DEV.GE.ZERO)THEN
          STATEV(20)=STATEV(20)+EINEQ
          DWT=(RR*DEQPL+SQRT(DALPHA(1)**2+DALPHA(2)**2+DALPHA(3)**2
     1     +DALPHA(4)**2+DALPHA(5)**2+
     2      DALPHA(6)**2)*DEQPL)*1000 
          WT=WT+DWT
      ENDIF
      DEEQ=STATEV(20)
      RR=RR_0+(RR_L-RR_0)*(ONE-AP*EXP(ONE-BR*DEEQ)) 
        IF(DEEQ.GT.TRIN_TH)THEN
        DELT=(ALPH-ONE)/ALPH
        DAMAGE=DAMAGE+ALPH*((D_CR-ZERO)**(ONE/ALPH)/
     1    LOG(TRIN_CR/TRIN_TH))*((D_CR-ZERO)**DELT)*DEQPL/DEEQ	 	 
       ELSE
        DAMAGE=DAMAGE
       ENDIF

      
C      
C       
C    
C
c            
      DO K1=1,NTENS    
        STATEV(K1)=EELAS(K1)
        STATEV(K1+NTENS)=EPLAS(K1)
        STATEV(K1+2*NTENS)=ALPHA(K1)
        STATEV(19)=RR
        STATEV(20)=DEEQ
        STATEV(24)=DPSTRAN(1)
        STATEV(26)=TEMP
        STATEV(30)=DAMAGE
        STATEV(31)=DEV
        STATEV(32)=SV
        STATEV(23)=DEQPL
        STATEV(35)=GG        
       END DO
C
      RETURN
      END  
      

