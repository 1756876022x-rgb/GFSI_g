

    !计算gamma模型的残值
    subroutine CalResidGamma(m,FQGammaM)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m   !定义变量
    real*8, external :: FLength,FOnset
    real*8 FQGammaM
    real*8 rc,rw,dS,Vn,TMuF,CMuF,Tf
    real*8 Qf(5),QfL(5),QfR(5),GammaF,GammaL,GammaR    !Qf原始变量(面心)
    real*8 RT,FTurb,fxsl(2:4),VgrdF(2:4),GammaDeriv(2:4),GammaFDeriv(2:4)
    integer j,n,nf



    !计算Gamma的空间导数
    GammaDeriv(:) = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m) !Green-Gauss Method
        nf = WGSYM(j); n = WGSYLJ(j)

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                GammaF = (GAMMAT(m)+GAMMAT(n))/2.   !算术平均
            else
                GammaF = GAMMAT(m)
            endif
        endif
        if((n < 0) .and. (n > -101)) GammaF = 0.    !处理边界
        if((n < -100) .and. (n > -200)) GammaF = GAMMAT(m)
        if((n < -200) .and. (n > -300)) GammaF = GAMMAT(m)
        if((n < -300) .and. (n > -500)) GammaF = GAMMAT(m)

        if(m == MLJWG(1,nf)) GammaDeriv(:) = GammaDeriv(:)+GammaF*FXSL_MX(:,nf) !求和
        if(m == MLJWG(2,nf)) GammaDeriv(:) = GammaDeriv(:)-GammaF*FXSL_MX(:,nf)
    enddo
    GammaDeriv(:) = GammaDeriv(:)/WGTJ(m)


    !开始残值项计算
    FQGammaM = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle

        !计算面心参数
        QfL(:) = YSBL(:,m)
        if(n < 0) QfR(:) = YSBL(:,m)
        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                QfR(:) = YSBL(:,n)  !右值的选取
            else
                QfR(:) = YSBL(:,m)
            endif
        endif

        Qf(:) = (QfL(:)+QfR(:))/2.; Tf = GAMMA_NS*Qf(5)/Qf(1)   !计算面心值
        VgrdF(:) = 0.
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)            !网格速度
        fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
        dS = .slqm. fxsl(:)

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then   !面心gamma值的计算
                GammaF = (GAMMAT(m)+GAMMAT(n))/2.
                GammaL = GAMMAT(m); GammaR = GAMMAT(n)
            else
                GammaF = GAMMAT(m)
                GammaL = GAMMAT(m); GammaR = GAMMAT(m)
            endif
            if(SFKY_WG(n) == 0)  then   !面心gamma导数值的计算
                GammaFDeriv(:) = (GammaDeriv(:)+CZ_NS(3:5,n))/2.
            else
                GammaFDeriv(:) = GammaDeriv(:)
            endif

        else        !处理边界
            GammaFDeriv(:) = GammaDeriv(:)

            if(n > -100) GammaF = 0.
            if((n < -200) .and. (n > -300)) GammaF = GAMMAT(m)
            if((n < -100) .and. (n > -200)) then       !远场
                rc = (Qf(2:4) .sldj. fxsl(:))/dS+5.*(dsqrt(Tf))
                rw = (UVW_inf .sldj. fxsl(:))/dS-5. 
                Vn = (rc+rw)/2.

                if(Vn <= 0.) then       !Flow into the Boundary
                    GammaF = 1.
                else
                    GammaF = GAMMAT(m)  !Flow outoff the Boundary
                endif
            endif

            GammaL = GAMMAT(m); GammaR = GAMMAT(m)
        endif


        ! 对流项
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
        FQGammaM = FQGammaM-Qf(1)*GammaF*Vn+(dabs(Vn))*(QfR(1)*GammaR-QfL(1)*GammaL)/2.


        CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)   !层流粘性系数
        TMuF = TLNX(m)
        if(n > 0) then
            if(SFKY_WG(n) == 0) TMuF = (TMuF+TLNX(n))/2.
        endif
        FQGammaM = FQGammaM+(CMuF+TMuF/SIGMA_F)*(GammaFDeriv(:) .sldj. fxsl(:))/LNS
    enddo


    Tf = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)   !层流粘性系数
    RT = YSBL(1,m)*KWT(1,m)/CMuF/KWT(2,m)
    FTurb = dexp(-RT*RT*RT*RT/16)
    FQGammaM = FQGammaM+C_A1*(FLength(m))*YSBL(1,m)*YBLM(m)*(dsqrt(GAMMAT(m)*(FOnset(m))))*(1-C_E1*GAMMAT(m))*WGTJ(m)
    FQGammaM = FQGammaM+C_A2*YSBL(1,m)*WQD(m)*GAMMAT(m)*FTurb*(1-C_E2*GAMMAT(m))*WGTJ(m)
    
    !加入非定常项
    if(SSJBS > DCDDCS) then
        FQGammaM = FQGammaM-(3*YSBL(1,m)*GAMMAT(m)*WGTJ(m)-4*YSBL1(1,m)*GAMMAT1(m)*WGTJ1(m)+ &
                   YSBL2(1,m)*GAMMAT2(m)*WGTJ2(m))/2./DTREAL
    endif
    end subroutine CalResidGamma



    !经验关系式
    function FLength(m)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m    !定义变量
    real*8 FLength,Ret2,Fsublayer,Tm,CMu,Rw


    Ret2 = RETHETA2(m)  !赋值
    if(Ret2 < 400) then
        FLength = 39.8189-0.011927*Ret2-0.000132567*Ret2*Ret2
    elseif((Ret2 >= 400) .and. (Ret2 < 596)) then
        FLength = 263.404-1.23939*Ret2+0.00194548*Ret2*Ret2-(1.01695E-6)*Ret2*Ret2*Ret2
    elseif((Ret2 >= 596) .and. (Ret2 < 1200)) then
        FLength = 0.6788-0.0003*Ret2
    else
        FLength = 0.3188
    endif

    !施加限制
    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)
    Rw = YSBL(1,m)*KWT(2,m)*((LNS*DWMZXJL(m))**2)/CMu/500.
    Fsublayer = dexp(-Rw*Rw*6.25000)
    FLength = FLength*(1-Fsublayer)+40*Fsublayer
    end function FLength


    !经验关系式
    function FOnset(m)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m   !定义变量
    real*8 FOnset
    real*8 Tm,CMu,ReV,RT,ReThetaC,FOnset1,FOnset2,FOnset3


    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)   !层流粘性系数
    ReV = LNS*YSBL(1,m)*DWMZXJL(m)*DWMZXJL(m)*YBLM(m)/CMu
    RT = YSBL(1,m)*KWT(1,m)/CMu/KWT(2,m)

    if(RETHETA2(m) <= 1870) then    !分段函数
        ReThetaC = -3.96035+1.0120656*RETHETA2(m)-(8.6823E-4)*RETHETA2(m)*RETHETA2(m) &
        +(6.96506E-7)*(RETHETA2(m)**3)-(1.74105E-10)*(RETHETA2(m)**4)
    else
        ReThetaC = -308.23+0.518*RETHETA2(m)
    endif

    FOnset1 = ReV/ReThetaC/2.193
    FOnset2 = dmin1(dmax1(FOnset1, FOnset1**4), dble(2))    !施加限制
    FOnset3 = dmax1(1-(RT*RT*RT*0.06400), dble(0))

    FOnset = dmax1(FOnset2-FOnset3, dble(0))
    end function FOnset
