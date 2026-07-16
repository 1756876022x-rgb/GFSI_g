

    !处理边界条件,调用返回的是Qf
    subroutine BoundaryTreat(nf,Qf)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 dS,ac,Vn,cc,rc,rs,Vt1,Vt2,ss,ba,fxMax,cosTheta,cb,c02,P0_Inlet,T0_Inlet,P_Outlet,T_Inlet
    real*8 Qf(5),VgrdF(2:4),vctr1(2:4),vctr2(2:4),fxsl(2:4),Vn1,Vn2
    integer m,n,m2,n2,m3,n3,kj,nk,kj2

    m = MLJWG(1,nf); n = MLJWG(2,nf)
    m2 = 0;

    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    !插值出边界面上的参数
    if(YFPZCG > 1 .and. BJWD == 0) then
        do kj = 1,5
            Qf(kj) = QTIDU(:,kj,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))
            Qf(kj) = YSBL(kj,m)+XZQ(kj,m)*Qf(kj)
        enddo
    
        if(Qf(1) <= 0 .or. Qf(5) <= 0) then
            Qf(1:5) = YSBL(:,m)
            iLimit_RuP = iLimit_RuP + 1
        endif
    else
        Qf(:) = YSBL(:,m)
    endif


    !开始处理边界条件
    !物面边界
    if((n < 0) .and. (n > -100)) then 

        !NS
        if(NXJSLX > 0) then
            Qf(1) = YSBL(1,m)             !绝热边界条件,推导出密度法向梯度为0
            Qf(2:4) = VgrdF(:)
            Qf(5) = YSBL(5,m)             !附面层压强法向梯度为0

            if(BMWD > 1.E-7) Qf(1) = GAMMA_NS*Qf(5)/BMWD    !给定壁面温度

        !Euler
        else
            fxsl(:) = FXSL_MX(:,nf)
            dS = .slqm. fxsl(:); fxsl(:) = fxsl(:)/dS       !单位化

            Vn1 = Qf(2:4) .sldj. fxsl(:)
            Vn2 = VgrdF(2:4) .sldj. fxsl(:)

            Qf(2:4) = Qf(2:4) + (Vn2 - Vn1) * fxsl(2:4)
        endif

        
    endif


    !远场边界,无反射边界, Modified from Wang Gang
    if((n < -100) .and. (n > -200)) then
        ac = dsqrt(GAMMA_NS*Qf(5)/Qf(1))
        dS = .slqm. FXSL_MX(:,nf)
        rc = (Qf(2:4) .sldj. FXSL_MX(:,nf))/dS + 2.*ac/(GAMMA_NS-1.)
        rs = (UVW_inf .sldj. FXSL_MX(:,nf))/dS - 2./(GAMMA_NS-1.) !注意,默认为XOZ平面
        Vn = (rc+rs)/2.
        cc = (GAMMA_NS-1.)*(rc-rs)/4.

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

            Qf(1) = cc*cc*cc*cc*cc      !密度
            Qf(5) = Qf(1)*cc*cc/GAMMA_NS
        endif

        !亚音速流出
        if((Vn >= 0.) .and. (Vn < cc)) then
            Vt1 = Qf(2:4) .sldj. vctr1(:)
            Vt2 = Qf(2:4) .sldj. vctr2(:)   !中间变量
            do kj = 2,4
                Qf(kj) = Vn*FXSL_MX(kj,nf)/dS+Vt1*vctr1(kj)+Vt2*vctr2(kj)
            enddo

            ba = cc/ac
            Qf(1) = Qf(1)*ba*ba*ba*ba*ba      !密度
            Qf(5) = Qf(1)*cc*cc/GAMMA_NS
        endif

        !超音速流入
        if(Vn <= -cc) then
            Qf(1) = 1.
            Qf(2:4) = UVW_inf(1:3)
            Qf(5) = 1./GAMMA_NS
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

        Qf(nk) = VgrdF(nk)
    endif
    end subroutine BoundaryTreat



    !建立边界上的虚网格,计算格心坐标gxzb和流场参数Qgx
    subroutine GhostCell(nf,gxzb,Qgx)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf      !定义变量
    real*8 ss,delt,fxMax
    real*8 gxzb(2:4),Qgx(5),VgrdF(2:4)
    integer m,n,kj,nk

    m = MLJWG(1,nf); n = MLJWG(2,nf)    !两个网格

    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    !先计算虚网格的格心坐标
    ss = .yspfh. FXSL_MX(:,nf)
    delt = (ZB_GX(:,m)-ZB_MX(:,nf)) .sldj. (FXSL_MX(:,nf))
    do kj = 2,4
        gxzb(kj) = ZB_GX(kj,m)-2.*delt*FXSL_MX(kj,nf)/ss
    enddo

    Qgx(:) = YSBL(:,m)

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
                else                        !等温
                    Qgx(1) = GAMMA_NS*Qgx(5)/BMWD
                    Qgx(1) = 2.*Qgx(1)-YSBL(1,m)

                endif
            endif
        endif
    endif


    !远场边界,注意:默认为迎角在XOZ平面
    if((n < -100) .and. (n > -200)) then
        !Qgx(1) = 1.
        !Qgx(2:4) = UVW_inf(1:3)
        !Qgx(5) = 1./GAMMA_NS
    endif


    !对称面边界
    if((n < -200) .and. (n > -300)) then
        Qgx(:) = YSBL(:,m)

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
    end subroutine GhostCell
