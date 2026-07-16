

    !计算KW模型的残值
    !mf=0---计算原始残差
    !mf=1---计算扰动之后K方程的残差
    !mf=2---计算扰动之后W方程的残差
    subroutine CalResidKW(m,mf,FQKWM)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m,mf    !定义变量
    real*8, external :: GammaSep
    real*8 FQKWM(2)
    real*8 rc,rw,Vn,dS,alpha,beta,sigK,sigW,KxWx
    real*8 Tm,CMu,CDKW,Tao1,Tao2,Tao3,TaoA,F1,F2,RY,GammaEff
    real*8 Tf,CMuF,TMuF,F1f,FDES,KProd,WProd,KDestr,WDestr
    real*8 Qf(5),QfL(5),QfR(5),KWf(2),KWfR(2),KWfL(2)    !Qf原始变量(面心)
    real*8 fxsl(2:4),VgrdF(2:4),KWDeriv(2:4,2),KWfDeriv(2:4,2)
    real*8 LL,Lvk,d2V,delt,QSAS
    real*8 Mt2,alf1,alf2,alf3
    integer j,n,nf

    !LNS = Re/Ma

    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)    !层流粘性系数
    Mt2 = 2*KWT(1,m)/Tm
    alf1 = 1; alf2 = 0.4000; alf3 = 0.2000


    !计算格心梯度
    if(mf == 0) then
        KWDeriv(:,1) = CZ_NS(3:5,m); KWDeriv(:,2) = GGBL(3:5,m)

    elseif(mf == 1) then
        KWDeriv(:,2) = GGBL(3:5,m)  !赋初值

        KWDeriv(:,1) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m) !Green-Gauss Method
            nf = WGSYM(j); n = WGSYLJ(j)

            if(n > 0) then
                if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                    KWf(1) = (KWT(1,m)+KWT(1,n))/2. !算术平均
                else
                    KWf(1) = KWT(1,m)
                endif
            endif
            if((n < 0) .and. (n > -101)) KWf(1) = 0     !处理边界
            if((n < -100) .and. (n > -200)) KWf(1) = KWFLOW(1)
            if((n < -200) .and. (n > -300)) KWf(1) = KWT(1,m)
            if((n < -300) .and. (n > -500)) KWf(1) = KWFLOW(1)

            if(m == MLJWG(1,nf)) KWDeriv(:,1) = KWDeriv(:,1)+KWf(1)*FXSL_MX(:,nf)   !求和
            if(m == MLJWG(2,nf)) KWDeriv(:,1) = KWDeriv(:,1)-KWf(1)*FXSL_MX(:,nf)
        enddo
        KWDeriv(:,1) = KWDeriv(:,1)/WGTJ(m)

    elseif(mf == 2) then
        KWDeriv(:,1) = CZ_NS(3:5,m)  !赋初值

        KWDeriv(:,2) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m) !Green-Gauss Method
            nf = WGSYM(j); n = WGSYLJ(j)

            if(n > 0) then
                if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                    KWf(2) = (KWT(2,m)+KWT(2,n))/2. !算术平均
                else
                    KWf(2) = KWT(2,m)
                endif
            endif
            if((n < 0) .and. (n > -101)) KWf(2) = 60.*CMu/(0.07500*YSBL(1,m)*(DWMZXJL(m)*LNS)**2)    !处理边界
            if((n < -100) .and. (n > -200)) KWf(2) = KWFLOW(2)
            if((n < -200) .and. (n > -300)) KWf(2) = KWT(2,m)
            if((n < -300) .and. (n > -500)) KWf(2) = KWFLOW(2)

            if(m == MLJWG(1,nf)) KWDeriv(:,2) = KWDeriv(:,2)+KWf(2)*FXSL_MX(:,nf)  !求和
            if(m == MLJWG(2,nf)) KWDeriv(:,2) = KWDeriv(:,2)-KWf(2)*FXSL_MX(:,nf)
        enddo
        KWDeriv(:,2) = KWDeriv(:,2)/WGTJ(m) !得到梯度
    endif


    if(NXJSLX == 30) then
        F1 = 1.; F2 = 1.
    else
        KxWx = KWDeriv(:,1) .sldj. KWDeriv(:,2) !矢量点积
        CDKW = dmax1(2.*SIGMAW2*YSBL(1,m)*KxWx/KWT(2,m),1.E-20)
        Tao1 = 500.*CMu/(YSBL(1,m)*KWT(2,m)*((DWMZXJL(m)*LNS)**2))
        Tao2 = 4.*SIGMAW2*YSBL(1,m)*KWT(1,m)/(CDKW*(DWMZXJL(m)*DWMZXJL(m)))
        Tao3 = dsqrt(KWT(1,m))/(CMu_KW*KWT(2,m)*DWMZXJL(m)*LNS)
        TaoA = dmin1(dmax1(Tao1,Tao3),Tao2)
        F1 = dtanh(TaoA**4)
        TaoA = dmax1(Tao1,2.*Tao3)
        F2 = dtanh(TaoA*TaoA)
    endif

    !考虑转捩，修正F1
    if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then
        RY = LNS*YSBL(1,m)*DWMZXJL(m)*(dsqrt(KWT(1,m)))/CMu
        F1 = dmax1(F1, dexp(-(RY/120.)**8))
    endif

    !开始残值项计算
    FQKWM(:) = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle

        !计算面心参数
        !包含面上的Q、K、omega以及K和Omega的空间导数
        !内场中,面心参数都为相邻格心参数的平均值.
        !边界处,面上流场变量（NS方程）取相邻网格格心值
        !边界处,面上湍流方程变量值的取法随边界类型变化
        QfL(:) = YSBL(:,m)
        if(n < 0) QfR(:) = YSBL(:,m)
        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                QfR(:) = YSBL(:,n)  !右值选取
            else
                QfR(:) = YSBL(:,m)
            endif
        endif

        Qf(:) = (QfL(:)+QfR(:))/2.; Tf = GAMMA_NS*Qf(5)/Qf(1)   !面心值
        
        !网格运动速度
        Vgrdf(:) = 0.
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,Vgrdf)

        fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
        dS = .slqm. fxsl(:)

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then      !面心的k和omega
                KWf(:) = (KWT(:,m)+KWT(:,n))/2.
                KWfL(:) = KWT(:,m); KWfR(:) = KWT(:,n) 
            else
                KWf(:) = KWT(:,m)
                KWfL(:) = KWT(:,m); KWfR(:) = KWT(:,m) 
            endif
            if(SFKY_WG(n) == 0) then      !面心k和omega的梯度
                KWfDeriv(:,1) = (KWDeriv(:,1)+CZ_NS(3:5,n))/2.
                KWfDeriv(:,2) = (KWDeriv(:,2)+GGBL(3:5,n))/2.
            else
                KWfDeriv(:,1) = KWDeriv(:,1)
                KWfDeriv(:,2) = KWDeriv(:,2)
            endif

        else    !边界处理
            if((n < 0) .and. (n > -101)) then !For wall
                KWf(1) = 0
                KWf(2) = 60.*CMu/(0.07500*YSBL(1,m)*(DWMZXJL(m)*LNS)**2)
            endif
            if((n < -200) .and. (n > -300)) KWf(:) = KWT(:,m) !Symmetry

            if((n < -100) .and. (n > -200)) then       !远场
                rc = (Qf(2:4) .sldj. fxsl(:))/dS+5.*(dsqrt(Tf))
                rw = (UVW_inf .sldj. fxsl(:))/dS-5. 
                Vn = (rc+rw)/2.

                if(Vn <= 0.) then   !Flow into the boundary
                    KWf(:) = KWFLOW(:)
                else                !Flow outoff the boundary
                    KWf(:) = KWT(:,m)
                endif
            endif

            KWfDeriv(:,:) = KWDeriv(:,:)
            KWfL(:) = KWT(:,m); KWfR(:) = KWT(:,m) !均取格心值
        endif

        !Advective term
        !用ROE格式离散对流通量
        Vn = (Qf(2:4)-Vgrdf(:)) .sldj. fxsl(:)
        FQKWM(:) = FQKWM(:)-Qf(1)*KWf(:)*Vn-(dabs(Vn))*(QfL(1)*KWfL(:)-QfR(1)*KWfR(:))/2.

        !Diffusion term
        CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)
        if((n < 0) .or. (NXJSLX == 30)) then
            F1f = F1; TMuF = TLNX(m)

        else
            dS = (DWMZXJL(m)+DWMZXJL(n))/2.     !物面距离的平均值
            KxWx = KWfDeriv(:,1) .sldj. KWfDeriv(:,2)
            CDKW = dmax1(2.*SIGMAW2*Qf(1)*KxWx/KWf(2),dble(1.E-20))
            Tao1 = 500.*CMuF/(Qf(1)*KWf(2)*dS*LNS*dS*LNS)
            Tao2 = 4.*SIGMAW2*Qf(1)*KWf(1)/(CDKW*dS*dS)
            Tao3 = dsqrt(KWf(1))/(CMu_KW*KWf(2)*dS*LNS)
            TaoA = dmin1(dmax1(Tao1,Tao3),Tao2)
            F1f = dtanh(TaoA**4)

            if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then !有转捩
                RY = LNS*Qf(1)*dS*(dsqrt(KWf(1)))/CMuF
                F1f = dmax1(F1f, dexp(-(RY/120.)**8))
            endif

            TMuF = TLNX(m)      !湍流粘性系数
            if(SFKY_WG(n) == 0) TMuF = (TMuF+TLNX(n))/2.
        endif

        sigK = F1f*SIGMAK1+(1.-F1f)*SIGMAK2
        sigW = F1f*SIGMAW1+(1.-F1f)*SIGMAW2

        FQKWM(1) = FQKWM(1)+(CMuF+sigK*TMuF)*(KWfDeriv(:,1) .sldj. fxsl(:))/LNS     !记录
        FQKWM(2) = FQKWM(2)+(CMuF+sigW*TMuF)*(KWfDeriv(:,2) .sldj. fxsl(:))/LNS
    enddo	  


    !Prodution term
    KProd = TLNX(m)*WQD(m)*WQD(m)/LNS

    !Destruction term
    if((mf == 0) .or. (mf == 1)) then
        FDES = 1.
        KDestr = -FDES*BETAS_KW*YSBL(1,m)*KWT(1,m)*KWT(2,m)*LNS
        KProd = dmin1(KProd,-20.*KDestr)


        if(ZLMX_TL == 0) then
            FQKWM(1) = FQKWM(1)+(KProd+KDestr)*WGTJ(m)
        elseif((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then
            !如果要预测分离引起的转捩
            GammaEff = dmax1(GAMMAT(m),GammaSep(m))
            FQKWM(1) = FQKWM(1)+(GammaEff*KProd+(dmin1(dmax1(GammaEff,0.1),1.))*KDestr)*WGTJ(m)
        endif
    endif


    if((mf == 0) .or. (mf == 2)) then
        !Prodution term
        alpha = F1*ALPHA1_KW+(1.-F1)*ALPHA2_KW
        WProd = alpha*KProd*KWT(2,m)/KWT(1,m)

        !Destruction term
        KxWx = KWDeriv(:,1) .sldj. KWDeriv(:,2)
        beta = F1*BETA1_KW+(1.-F1)*BETA2_KW
        WDestr = -beta*YSBL(1,m)*KWT(2,m)*KWT(2,m)*LNS
        WDestr = WDestr+2.*(1.-F1)*SIGMAW2*YSBL(1,m)*KxWx/KWT(2,m)/LNS

        FQKWM(2) = FQKWM(2)+(WProd+WDestr)*WGTJ(m)
    endif
    
    
    !加入非定常项
    if(SSJBS > DCDDCS) then
        FQKWM(1) = FQKWM(1)-(3*YSBL(1,m)*KWT(1,m)*WGTJ(m)-4*YSBL1(1,m)*KWT1(1,m)*WGTJ1(m)+  &
                   YSBL2(1,m)*KWT2(1,m)*WGTJ2(m))/2./DTREAL
        FQKWM(2) = FQKWM(2)-(3*YSBL(1,m)*KWT(2,m)*WGTJ(m)-4*YSBL1(1,m)*KWT1(2,m)*WGTJ1(m)+  &
                   YSBL2(1,m)*KWT2(2,m)*WGTJ2(m))/2./DTREAL
    endif
    end subroutine CalResidKW



    !经验关系式
    !用于修正KW方程（考虑转捩），计算GammaSep
    function GammaSep(m)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m    !定义变量
    real*8, external :: FThetaT
    real*8 GammaSep,Tm,CMu,s1,ReV,RT,ReThetaC,Freattach

    s1 = 2.

    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)    !层流粘性系数
    ReV = LNS*YSBL(1,m)*DWMZXJL(m)*DWMZXJL(m)*YBLM(m)/CMu
    RT = YSBL(1,m)*KWT(1,m)/CMu/KWT(2,m)

    if(RETHETA2(m) <= 1870.) then   !分段函数
        ReThetaC = -3.96035+1.0120656*RETHETA2(m)-(8.6823E-4)*RETHETA2(m)*RETHETA2(m) &
        +(6.96506E-7)*(RETHETA2(m)**3)-(1.74105E-10)*(RETHETA2(m)**4)
    else
        ReThetaC = -308.23+0.518*RETHETA2(m)
    endif

    Freattach = dexp(-(RT/20.)**4)
    GammaSep = ReV/ReThetaC/3.235-1.    !中间值
    GammaSep = (dmax1(GammaSep,0.))*s1*Freattach
    GammaSep = (dmin1(GammaSep,2.))*(FThetaT(m))
    end function GammaSep
