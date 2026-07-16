

    !计算SA模型的残值
    subroutine CalResidSA(m,FQSAM)  
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m   !定义变量
    real*8 FQSAM
    real*8 rc,rw,Vn,Tf,FQSA_UW,CMu,TMu,CMuF,SVc,cc,zdtzz_dl,gm,Tm
    real*8 dS,DD,DDM,DDN,eps2,eps4,gama,ft2,fv1,fv2,fv3,rs,gs,fw,cw1
    real*8 Qf(5),QfL(5),QfR(5),VcF,VcL,VcR    !Qf原始变量(面心)
    real*8 fxsl(2:4),VgrdF(2:4),VcDeriv(2:4),VcfDeriv(2:4)
    integer j,n,nf,jj,nn

    
    !计算格心梯度：Green-Gauss Method
    VcDeriv(:) = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j); n = WGSYLJ(j)

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                VcF = (VC(m)+VC(n))/2.  !算术平均
            else
                VcF = VC(m)
            endif
        endif
        if((n < 0) .and. (n > -101)) VcF = 0.   !处理边界
        if((n < -100) .and. (n > -200)) VcF = VCFLOW
        if((n < -200) .and. (n > -300)) VcF = VC(m)
        if((n < -300) .and. (n > -500)) VcF = VCFLOW

        if(m == MLJWG(1,nf)) VcDeriv(:) = VcDeriv(:)+VcF*FXSL_MX(:,nf)  !求和
        if(m == MLJWG(2,nf)) VcDeriv(:) = VcDeriv(:)-VcF*FXSL_MX(:,nf)
    enddo
    VcDeriv(:) = VcDeriv(:)/WGTJ(m)


    !开始残值项计算
    FQSAM = 0.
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

        Qf(:) = (QfL(:)+QfR(:))/2.  !面心值

        !网格运动速度
        VgrdF(:) = 0.
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

        fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
        dS = .slqm. fxsl(:); fxsl(:) = fxsl(:)/dS

        if(n > 0) then
            if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then   !计算面心的工作变量
                VcF = (VC(m)+VC(n))/2.
                VcL = VC(m); VcR = VC(n)
            else
                VcF = VC(m)
                VcL = VC(m); VcR = VC(m)
            endif
            if(SFKY_WG(n) == 0)  then   !计算面心工作变量的梯度
                VcfDeriv(:) = (VcDeriv(:)+CZ_NS(3:5,n))/2.
            else
                VcfDeriv(:) = VcDeriv(:)
            endif

        else        !处理边界条件
            VcfDeriv(:) = VcDeriv(:)

            if(n > -100) VcF = 0.
            if((n < -200) .and. (n > -300)) VcF = VC(m)
            if((n < -100) .and. (n > -200)) then       !远场
                rc = (Qf(2:4) .sldj. fxsl(:))+5.*(dsqrt(GAMMA_NS*Qf(5)/Qf(1)))
                rw = (UVW_inf .sldj. fxsl(:))-5.
                Vn = (rc+rw)/2.

                if(Vn <= 0.) then	    !Flow into the Boundary
                    VcF = VcFlow
                else                    !Flow outoff the Boundary
                    VcF = VC(m)
                endif
            endif

            VcL = VC(m); VcR = VC(m)
        endif

        fxsl(:) = fxsl(:)*dS
        
        Tf = GAMMA_NS*Qf(5)/Qf(1)
        CMuF = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)   !层流粘性系数
        SVc = VcfDeriv(:) .sldj. fxsl(:)
        FQSAM = FQSAM+(CMuF+(1.+CB2_SA)*Qf(1)*VcF)*SVc/SIGMASA/LNS
        FQSAM = FQSAM-YSBL(1,m)*VC(m)*SVc*CB2_SA/SIGMASA/LNS
        
        !计算最大特征值
        Vn = (Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)
        cc = dsqrt(GAMMA_NS*Qf(5)/Qf(1))
        zdtzz_dl = dabs(Vn)
        
        ! 对流项，ROE: 中心+耗散
        FQSAM = FQSAM - Qf(1)*VcF*((Qf(2:4)-VgrdF(:)) .sldj. fxsl(:)) &
        + zdtzz_dl*(QfR(1)*VcR-QfL(1)*VcL)/2.
    enddo

    Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)   !层流粘性系数
    gama = YSBL(1,m)*VC(m)/CMu
    fv1 = (gama**3)/(gama**3+CV1_SA**3)
    fv2 = 1.-gama/(1.+gama*fv1)
    fv3 = (1.+gama*fv1)*(1.-fv2)/(dmax1(gama,0.001))

    ! 源项
    ft2 = 0.    !CT3_SA*dexp(-CT4_SA*(gama*gama))
    FQSAM = FQSAM+CB1_SA*(1.-ft2)*fv3*WQD(m)*YSBL(1,m)*VC(m)*WGTJ(m)

    !计算距离尺度
    dS = DWMZXJL(m)

    ! 耗散项
    rs = VC(m)/(LNS*fv3*WQD(m)*((KAPPA_SA*dS)**2)+VC(m)*fv2)
    !rs = dmin1(rs,dble(10))
    gs = rs+CW2_SA*(rs**6-rs)
    fw = ((gs**(-6)+CW3_SA**(-6))/(1.+CW3_SA**(-6)))**(-1./6.)
    cw1 = CB1_SA/KAPPA_SA/KAPPA_SA+(1.+CB2_SA)/SIGMASA
    FQSAM = FQSAM+WGTJ(m)*(CB1_SA*((1.-ft2)*fv2+ft2)/KAPPA_SA/KAPPA_SA-cw1*fw)    &     !残值
    *YSBL(1,m)*((VC(m)/dS)**2)/LNS
    
    !加入非定常项
    if(SSJBS > DCDDCS) then
        !非定常项由单侧二阶差分求得            
        FQSAM = FQSAM-(3*YSBL(1,m)*VC(m)*WGTJ(m)-4*YSBL1(1,m)*VC1(m)*WGTJ1(m)+  &
        YSBL2(1,m)*VC2(m)*WGTJ2(m))/2./DTREAL
    endif
    end subroutine CalResidSA
