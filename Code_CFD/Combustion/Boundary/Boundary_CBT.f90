    !zcx:化学反应边界条件处理
    !处理边界条件,调用返回的是Qf
    !远场边界处组分密度可能有问题
    subroutine BoundaryTreat_CBT(nf,Qf)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer, intent (in) :: nf  !面编号
    real*8 dS,ac,Vn,cc,rc,rs,Vt1,Vt2,ss,ba,fxMax,cosTheta,cb,c02
    real*8 Qf(5+ZFGS),VgrdF(2:4),vctr1(2:4),vctr2(2:4),fxsl(2:4),Vn1,Vn2,Rho0
    integer m,n,m2,n2,m3,n3,kj,nk,kj2,iLimit_ZF
    real*8 Gamma,RhoR,R_in,T_Inlet,T_outlet !当前网格面的Gmma值，RhoR的值，入口R值，雷曼无反射后的T值(分入口和出口)
    real*8 Rho_in,T_in,P_in   !定义内场的流场值，用于Riemann无反射边界条件出口
    real*8 ZFtmp(ZFGS)


    iLimit_ZF = 0
    m  = MLJWG(1,nf)
    n  = MLJWG(2,nf)
    m2 = 0;

    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    !插值出边界面上的参数
    !二阶精度
    if(YFPZCG > 1 .and. BJWD == 0) then
        do kj = 1,5
            Qf(kj) = QTIDU(:,kj,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))
            Qf(kj) = YSBL(kj,m)+XZQ(kj,m)*Qf(kj)
        enddo

        do kj = 6,5+ZFGS
            Qf(kj)  = STIDU(:,kj-5,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))  !矢量点积
            Qf(kj)  = ZFBL(kj-5,m)+XZQ_CBT(kj-5,m)*Qf(kj)                     !面心左值   

            if(Qf(kj) <=0 ) iLimit_ZF = 1
        enddo

        
        if(Qf(1) <= 0 .or. Qf(5) <= 0 .or. iLimit_ZF == 1) then
            Qf(1:5)      = YSBL(:,m)
            Qf(6:5+ZFGS) = ZFBL(:,m)
            iLimit_RuP   = iLimit_RuP + 1
        endif
        
        
    !一阶精度
    else
        Qf(1:5)      = YSBL(:,m)
        Qf(6:5+ZFGS) = ZFBL(:,m)
    endif

    !合并密度
    if(ZFGS>1) Qf(5+ZFGS)=Qf(1)-sum(Qf(6:4+ZFGS))

    !开始处理边界条件
    !物面边界
    if((n < 0) .and. (n > -100)) then 

        !! 组分方程，无催化壁面
        !! 下面的暂时注释掉，为考虑密度的守恒！！！
        !do kj = 6,5+ZFGS
        !    Qf(kj) = ZFBL(kj-5,m)
        !end do


        !NS 
        if(NXJSLX > 0) then
            Qf(1) = YSBL(1,m)             !绝热边界条件,推导出密度法向梯度为0
            Qf(2:4) = VgrdF(:)
            Qf(5) = YSBL(5,m)             !附面层压强法向梯度为0
            QF(6:5+ZFGS)=ZFBL(1:ZFGS,m)

            if(BMWD > 1.E-7) then
                RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
                Qf(1) = Qf(5)*Qf(1)/(BMWD*RhoR)    !给定壁面温度 SOS
                !更新各组分密度
                Rho0 = 0.d0
                do kj = 6,5+ZFGS
                    Rho0 = Rho0 + QF(kj)
                end do
                Zftmp(1:ZFGS)=Qf(6:5+ZFGS)
                QF(6:5+ZFGS) = Qf(1)*ZFtmp(1:ZFGS)/Rho0

            endif


            !Euler
        else
            fxsl(:) = FXSL_MX(:,nf)
            dS = .slqm. fxsl(:)
            fxsl(:) = fxsl(:)/dS       !单位化

            Vn1 = Qf(2:4) .sldj. fxsl(:)
            Vn2 = VgrdF(2:4) .sldj. fxsl(:)

            Qf(2:4) = Qf(2:4) + (Vn2 - Vn1) * fxsl(2:4)
        endif


    endif


    !远场边界,无反射边界, Modified from Wang Gang]
    !关于Gamma的定义可能还有问题
    if((n < -100) .and. (n > -200)) then

        !计算Gamma值
        call Gamma_Calc(Qf(1:5),Qf(6:5+ZFGS),Gamma)
        RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
        R_in=RhoR/sum(Qf(6:5+ZFGS))
        
        !zcx for debug
        if(Qf(5)<0) Qf(5)=0.01d0
        ac = dsqrt(Gamma*Qf(5)/Qf(1))
        dS = .slqm. FXSL_MX(:,nf)
        rc = (Qf(2:4) .sldj. FXSL_MX(:,nf))/dS + 2.*ac/(Gamma-1.d0)
        rs = (UVW_inf .sldj. FXSL_MX(:,nf))/dS - 2./(Gamma-1.d0) !注意,默认为XOZ平面
        Vn = (rc+rs)/2.
        cc = (Gamma-1.)*(rc-rs)/4.

        !计算切向
        vctr1(:) = 0; vctr2(:) = 0
        do kj = 2,4
            vctr1(kj) = ZB_JD(kj,MSYJD(MSYJDXH(nf-1)+3))-ZB_JD(kj,MSYJD(MSYJDXH(nf-1)+1))
        enddo
        call CrossProduct(vctr1(:),FXSL_MX(:,nf),vctr2(:))  !矢量叉乘

        ss = .slqm. vctr1(:); vctr1(:) = vctr1(:)/ss
        ss = .slqm. vctr2(:); vctr2(:) = vctr2(:)/ss

        !亚音速流入
        if((Vn < 0.) .and. (Vn > -cc)) then     !注意,默认为XOZ平面
            Vt1 = vctr1(2:4) .sldj. UVW_inf
            Vt2 = vctr2(2:4) .sldj. UVW_inf
            do kj = 2,4
                Qf(kj) = Vn*FXSL_MX(kj,nf)/dS+Vt1*vctr1(kj)+Vt2*vctr2(kj)
            enddo

            ! SuYD 注： 此处始终觉得有问题，在哪里？？
            !Zcx此处修改：根据一维等熵关系式
            T_inlet=dsqrt(cc*cc/(R_in*Gamma))
            Qf(1) = T_inlet**(1.d0/(Gamma-1.d0))      !密度
            Qf(5) = Qf(1)**(Gamma)/TzGamma   !压强

            ! 组分变量，这里默认用入口处的密度无量纲化！！可能有问题！！
            !zcx检查，缩放，按比例走，应该没有问题
            Rho0 = 0.d0
            do kj = 6,5+ZFGS
                Rho0 = Rho0 + QF(kj)
            end do
            QF(6:5+ZFGS) = Qf(1)*ZFBL_BD(:)/Rho0
        endif

        !亚音速流出
        if((Vn >= 0.) .and. (Vn < cc)) then
            Vt1 = Qf(2:4) .sldj. vctr1(:)
            Vt2 = Qf(2:4) .sldj. vctr2(:)   !中间变量
            do kj = 2,4
                Qf(kj) = Vn*FXSL_MX(kj,nf)/dS+Vt1*vctr1(kj)+Vt2*vctr2(kj)
            enddo

            !Zcx此处修改：根据一维等熵关系式
            Rho_in=Qf(1)
            P_in=Qf(5)
            T_in=P_in/(Rho_in*R_in)
            T_outlet=dsqrt(cc*cc/(R_in*Gamma))
            Qf(1) = ((T_outlet/T_in)**(1.d0/(Gamma-1.d0))) * Rho_in      !密度
            Qf(5) = ((Qf(1)/Rho_in)**(Gamma)) * P_in   !压强


            ! 组分变量，这里用密度外推
            Rho0 = 0.d0
            do kj = 6,5+ZFGS
                Rho0 = Rho0 + QF(kj)
            end do
            QF(6:5+ZFGS) = Qf(1)/Rho0*QF(6:5+ZFGS)
        endif

        !超音速流入 SOS 此处只适用于单边界的情况
        if(Vn <= -cc) then
            Qf(1) = 1.
            Qf(2:4) = UVW_inf(1:3)
            Qf(5) = 1.0d0/TZGamma

            ! 组分变量
            QF(6:5+ZFGS) = ZFBL_BD(:)
        endif

        !超音速流出
    endif


    !对称面边界
    if((n < -200) .and. (n > -300)) then
        !查找对称面
        nk = 2; fxMax = dabs(FXSL_MX(2,nf))
        if(fxMax < dabs(FXSL_MX(3,nf))) then
            nk = 3; fxMax = dabs(FXSL_MX(3,nf))
        endif
        if(fxMax < dabs(FXSL_MX(4,nf))) then    !找出最大的
            nk = 4; fxMax = dabs(FXSL_MX(4,nf))
        endif

        ! Mod 考察对称面
        Qf(nk) = VgrdF(nk)
        ! Mod 考察对称面
    endif
    end subroutine 


    !建立边界上的虚网格,计算格心坐标gxzb和流场参数Qgx
    !组分变量直接使用对称性得到
    !赵承熙修改
    subroutine GhostCell_CBT(nf,gxzb,Qgx)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer, intent (in) :: nf      !定义变量
    real*8 ss,delt,fxMax
    real*8 gxzb(2:4),Qgx(5+ZFGS),VgrdF(2:4)
    real*8 RhoR
    integer m,n,kj,nk
    real*8 Rho0
    real*8 Zftmp(1:ZFGS)
    
    m = MLJWG(1,nf); n = MLJWG(2,nf)    !两个网格

    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    !先计算虚网格的格心坐标
    ss = .yspfh. FXSL_MX(:,nf)
    delt = (ZB_GX(:,m)-ZB_MX(:,nf)) .sldj. (FXSL_MX(:,nf))
    do kj = 2,4
        gxzb(kj) = ZB_GX(kj,m)-2.*delt*FXSL_MX(kj,nf)/ss
    enddo

    Qgx(1:5)      = YSBL(1:5,m)
    Qgx(6:5+ZFGS) = ZFBL(:,m)

    !再计算虚网格的格心参数
    !物面边界
    if((n < 0) .and. (n > -100)) then 
        if(NXJSLX == 0) then   !滑移边界
            delt = YSBL(2:4,m) .sldj. FXSL_MX(:,nf)

            do kj = 2,4
                !Qgx(kj) = 2.*VgrdF(kj)+YSBL(kj,m)-2.*delt*FXSL_MX(kj,nf)/ss   !原公式仅能保证物面法向无穿透
                Qgx(kj) = 2.*(VgrdF(2:4) .sldj. FXSL_MX(:,nf)) * FXSL_MX(kj,nf) / ss + YSBL(kj,m)-2.*delt*FXSL_MX(kj,nf)/ss
            enddo
            Qgx(1) = YSBL(1,m)            !直接用物理网格的值,此处可以进一步通过插值提高精度
            Qgx(5) = YSBL(5,m)

        else                   !无滑移边界
            do kj = 2,4
                Qgx(kj) = 2.*VgrdF(kj)-YSBL(kj,m)
            enddo
            Qgx(5) = YSBL(5,m)              !附面层压强法向梯度为0
            if(NXJSLX > 0) then
                if(BMWD < 1.E-7) then       !绝热边界条件,推导出密度法向梯度为0
                    Qgx(1) = YSBL(1,m)
                    Qgx(6:5+ZFGS)=ZFBL(1:ZFGS,m)
                else                        !等温 SOS此处的定义还需要斟酌!!!
                    RhoR = Vecdot(Qgx(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)                
                    Qgx(1) = Qgx(5)*sum(Qgx(6:5+ZFGS))/(BMWD*RhoR)    !给定壁面温度SOS
                    Qgx(1) = 2.*Qgx(1)-YSBL(1,m)

                    !更新各组分密度
                    Rho0 = 0.d0
                    do kj = 6,5+ZFGS
                        Rho0 = Rho0 + Qgx(kj)
                    end do
                    Zftmp(1:ZFGS)=Qgx(6:5+ZFGS)
                    Qgx(6:5+ZFGS) = Qgx(1)*ZFtmp(1:ZFGS)/Rho0
                    
                endif
            endif
        endif
    endif


    !远场边界,注意:默认为迎角在XOZ平面
    !只适用于单边界的条件
    if((n < -100) .and. (n > -200)) then
        Qgx(1) = 1.
        Qgx(2:4) = UVW_inf(1:3)
        Qgx(5) = 1./TZGamma    
        do kj = 6,5+ZFGS
            Qgx(kj) = ZFBL_BD(kj-5)
        enddo
    endif


    !对称面边界
    if((n < -200) .and. (n > -300)) then
        Qgx(1:5) = YSBL(1:5,m)
        do kj = 6,5+ZFGS
            Qgx(kj) = ZFBL(kj-5,m)
        enddo

        !查找对称面
        nk = 2; fxMax = dabs(FXSL_MX(2,nf))
        if(fxMax < dabs(FXSL_MX(3,nf))) then
            nk = 3; fxMax = dabs(FXSL_MX(3,nf))
        endif
        if(fxMax < dabs(FXSL_MX(4,nf))) then
            nk = 4; fxMax = dabs(FXSL_MX(4,nf))
        endif

        !Qgx(nk) = -Qgx(nk)
        Qgx(nk) = 2*VgrdF(nk) - Qgx(nk)
    endif
    end subroutine GhostCell_CBT