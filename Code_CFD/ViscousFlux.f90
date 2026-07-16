    !计算粘性通量项
    subroutine ViscousFlux(nf,flux)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 Tf,CMu,TMu,TLMu,TLMu2
    real*8 Txx,Txy,Txz,Tyy,Tyz,Tzz,Qx,Qy,Qz
    real*8 DD(5),Qf(5),flux(5),QfDeriv(2:4,2:5)   !QfDeriv(:,i)表示变量i的空间导数,2-4为u-v-w,5为T
    integer m,n,kj

    !计算面心参数的空间导数
    if(MXDSJSFF == 1) call Deriv_GreenGauss(nf,QfDeriv)
    if(MXDSJSFF == 2) call Deriv_Reconstruct(nf,QfDeriv)

    !计算面心参数
    call RECONSTRFACPARA(nf,Qf)

    Tf = GAMMA_NS*Qf(5)/Qf(1)
    CMu = (Tf**1.5)*(LLWD+110)/(Tf*LLWD+110)

    !如果是湍流计算
    if(NXJSLX >= 20) then   
        m = MLJWG(1,nf); n = MLJWG(2,nf)
        TMu = TLNX(m)
        if(n > 0) then  !有邻居
            if(SFKY_WG(n) == 0) TMu = (TLNX(m)+TLNX(n))/2.
        endif
        TLMu = CMu+TMu
        TLMu2 = (CMu/CLPRANDTL+TMu/TLPRANDTL)/(GAMMA_NS-1.)
    else
        TLMu = CMu
        TLMu2 = CMu/CLPRANDTL/(GAMMA_NS-1.)
    endif

    if(SFZDC==0)then
        Txx = TLMu*( 4.*QfDeriv(2,2)-2.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
        Tyy = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
        Tzz = TLMu*(-2.*QfDeriv(2,2)-2.*QfDeriv(3,3)+4.*QfDeriv(4,4))/3.

    elseif(SFZDC==1)then
        !if(ZB_MX(4,nf)>0.d0)then
        !    Txx = TLMu*( 4.d0*QfDeriv(2,2)-2.d0*QfDeriv(4,4)-2.d0*Qf(4)/max(1e-16,ZB_MX(4,nf)))/3.d0
        !    Tzz = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(4,4)-2.d0*Qf(4)/max(1e-16,ZB_MX(4,nf)))/3.d0
        !else
        !    Txx = TLMu*( 4.d0*QfDeriv(2,2)-2.d0*QfDeriv(4,4)+2.d0*Qf(4)/max(1e-16,-ZB_MX(4,nf)))/3.d0
        !    Tzz = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(4,4)+2.d0*Qf(4)/max(1e-16,-ZB_MX(4,nf)))/3.d0
        !endif

        if(dabs(ZB_MX(4,nf))<1e-14)then
            Txx = TLMu*( 4.*QfDeriv(2,2)-2.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
            Tzz = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
        else
            Txx = TLMu*( 4.d0*QfDeriv(2,2)-2.d0*QfDeriv(4,4)-2.d0*Qf(4)/ZB_MX(4,nf) )/3.d0
            Tzz = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(4,4)-2.d0*Qf(4)/ZB_MX(4,nf) )/3.d0
        endif
        Tyy = 0.d0

    elseif(SFZDC==2) then
        Txx = TLMu*( 4.d0*QfDeriv(2,2)-2.d0*QfDeriv(3,3)-2.d0*Qf(3)/max(1e-16,ZB_MX(3,nf)))/3.d0
        Tyy = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(3,3)-2.d0*Qf(3)/max(1e-16,ZB_MX(3,nf)))/3.d0
        Tzz= TLMu*(-2.*QfDeriv(2,2)-2.*QfDeriv(3,3)-2.d0*Qf(3)/max(1e-16,ZB_MX(3,nf))+6.*QfDeriv(4,4))/3.

    endif

    Txy = TLMu*(QfDeriv(3,2)+QfDeriv(2,3))
    Txz = TLMu*(QfDeriv(4,2)+QfDeriv(2,4))
    Tyz = TLMu*(QfDeriv(4,3)+QfDeriv(3,4))
    Qx = TLMu2*QfDeriv(2,5) !热通量
    Qy = TLMu2*QfDeriv(3,5)
    Qz = TLMu2*QfDeriv(4,5)

    DD(1) = 0.  !计算粘性通量
    DD(2) = Txx*FXSL_MX(2,nf)+Txy*FXSL_MX(3,nf)+Txz*FXSL_MX(4,nf)
    DD(3) = Txy*FXSL_MX(2,nf)+Tyy*FXSL_MX(3,nf)+Tyz*FXSL_MX(4,nf)
    DD(4) = Txz*FXSL_MX(2,nf)+Tyz*FXSL_MX(3,nf)+Tzz*FXSL_MX(4,nf)
    DD(5) = (Qf(2)*Txx+Qf(3)*Txy+Qf(4)*Txz+Qx)*FXSL_MX(2,nf)    &
    +(Qf(2)*Txy+Qf(3)*Tyy+Qf(4)*Tyz+Qy)*FXSL_MX(3,nf)   &
    +(Qf(2)*Txz+Qf(3)*Tyz+Qf(4)*Tzz+Qz)*FXSL_MX(4,nf)

    !加入面通量项
    do kj = 1,5
        flux(kj) = flux(kj)-DD(kj)/LNS
    enddo

    end subroutine ViscousFlux


    !将面及其两侧的网格格心组成控制体,运用Green-Gauss公式求解面心的空间导数QfDeriv
    subroutine Deriv_GreenGauss(nf,QfDeriv)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8, external :: Vol_SMT2
    real*8 Tf,tj,tj2,vctr(2:4)
    real*8 gxzb(2:4),Qgx(5),Qf(5),QfDeriv(2:4,2:5)
    integer m,n,nd,n1,n2,n3

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !计算邻居网格格心坐标gxzb和流场参数Qgx
    if(n < 0) then
        call GhostCell(nf,gxzb,Qgx)    !计算虚网格格心坐标gxzb和流场参数Qgx
    else
        if(SFKY_WG(n) == 0) Qgx(:) = YSBL(:,n)
        if(SFKY_WG(n) /= 0) Qgx(:) = YSBL(:,m)      !嵌套网格,退化为0阶
        gxzb(:) = ZB_GX(:,n)
    endif

    QfDeriv(:,:) = 0.
    do nd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        n1 = MSYJD(nd)
        
        !保证向量不回头，围绕面转圈
        if(nd < MSYJDXH(nf)) then
            n2 = MSYJD(nd+1)
        else
            n2 = MSYJD(MSYJDXH(nf-1)+1)
        endif

        !计算m侧
        vctr(:) = 0.
        call CrossProduct(ZB_JD(:,n2)-ZB_JD(:,n1),ZB_GX(:,m)-ZB_JD(:,n1),vctr(:))   !面法向
        vctr(:) = vctr(:)/2.

        Qf(:) = (YSBL_JD(:,n1)+YSBL_JD(:,n2)+YSBL(:,m))/3.   !面参数
        Tf = GAMMA_NS*Qf(5)/Qf(1)

        QfDeriv(:,2) = QfDeriv(:,2)+Qf(2)*vctr(:)
        QfDeriv(:,3) = QfDeriv(:,3)+Qf(3)*vctr(:)
        QfDeriv(:,4) = QfDeriv(:,4)+Qf(4)*vctr(:)
        QfDeriv(:,5) = QfDeriv(:,5)+Tf*vctr(:)

        !计算n侧
        vctr(:) = 0.
        call CrossProduct(gxzb(:)-ZB_JD(:,n1),ZB_JD(:,n2)-ZB_JD(:,n1),vctr(:))   !面法向
        vctr(:) = vctr(:)/2.

        Qf(:) = (YSBL_JD(:,n1)+YSBL_JD(:,n2)+Qgx(:))/3.   !面参数
        Tf = GAMMA_NS*Qf(5)/Qf(1)

        QfDeriv(:,2) = QfDeriv(:,2)+Qf(2)*vctr(:)
        QfDeriv(:,3) = QfDeriv(:,3)+Qf(3)*vctr(:)
        QfDeriv(:,4) = QfDeriv(:,4)+Qf(4)*vctr(:)
        QfDeriv(:,5) = QfDeriv(:,5)+Tf*vctr(:)
        
    enddo

    !计算体积
    tj = 0.; tj2 = 0.
    n1 = MSYJD(MSYJDXH(nf-1)+1)
    do nd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1   !第一个四面体
        n2 = MSYJD(nd)
        n3 = MSYJD(nd+1)

        tj = tj-Vol_SMT2(n1,n2,n3,gxzb)
    enddo

    n1 = MSYJD(MSYJDXH(nf-1)+1)
    do nd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1   !第二个四面体
        n2 = MSYJD(nd)
        n3 = MSYJD(nd+1)

        tj2 = tj2+Vol_SMT2(n1,n2,n3,ZB_GX(:,m))
    enddo

    tj = tj+tj2; tj = dabs(tj) 
    QfDeriv(:,:) = QfDeriv(:,:)/tj
    end subroutine Deriv_GreenGauss


    
    !第四个点为gxzb，返回四面体的体积
    function Vol_SMT2(n1,n2,n3,gxzb)
    use MODULE_CFD
    implicit none
    real*8 Vol_SMT2
    real*8, intent (in) :: gxzb(2:4)
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3
    integer, intent (in) :: n1,n2,n3

    a1 = gxzb(3)-ZB_JD(3,n1)
    a2 = gxzb(3)-ZB_JD(3,n2)
    a3 = gxzb(3)-ZB_JD(3,n3)
    b1 = gxzb(4)-ZB_JD(4,n1)
    b2 = gxzb(4)-ZB_JD(4,n2)
    b3 = gxzb(4)-ZB_JD(4,n3)
    c1 = gxzb(2)-ZB_JD(2,n1)
    c2 = gxzb(2)-ZB_JD(2,n2)
    c3 = gxzb(2)-ZB_JD(2,n3)
    Vol_SMT2 = (c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1))/6.
    end function Vol_SMT2



    !插值计算
    subroutine Deriv_Reconstruct(nf,QfDeriv)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8 TFL,TFR,TFm,TFn,ssq,ssf,xtfm,xtfn,qr,qrm,qrn,ss2,Lv
    real*8 vctr1(2:4),vctr2(2:4),QfL(5),QfR(5),QfDeriv(2:4,2:5)
    integer m,n,n1,n2

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    QfDeriv(:,2:4) = QTIDU(:,2:4,m)
    QfDeriv(:,5) = TTIDU(:,m)

    if(n < 0) return

    if(WGTSZS > 1) then
        if((SFKY_WG(m) /= 0) .or. (SFKY_WG(n) /= 0)) return
    endif

    QfDeriv(:,:) = 0.

    ss2 = (.slqm. (ZB_GX(:,m)-ZB_MX(:,nf)))/(.slqm. (ZB_GX(:,n)-ZB_MX(:,nf)))   !中间变量

    QfDeriv(:,2) = QTIDU(:,2,m)+ss2*QTIDU(:,2,n)
    QfDeriv(:,3) = QTIDU(:,3,m)+ss2*QTIDU(:,3,n)
    QfDeriv(:,4) = QTIDU(:,4,m)+ss2*QTIDU(:,4,n)
    QfDeriv(:,5) = TTIDU(:,m)+ss2*TTIDU(:,n)  !温度梯度
    QfDeriv(:,:) = QfDeriv(:,:)/(1+ss2)

    !格心连线
    vctr1(:) = ZB_GX(:,n)-ZB_GX(:,m) 
    ss2 = .yspfh. vctr1(:)

    qr = QfDeriv(:,2) .sldj. vctr1(:)
    QfDeriv(:,2) = QfDeriv(:,2)-(qr-YSBL(2,n)+YSBL(2,m))*vctr1(:)/ss2

    qr = QfDeriv(:,3) .sldj. vctr1(:)
    QfDeriv(:,3) = QfDeriv(:,3)-(qr-YSBL(3,n)+YSBL(3,m))*vctr1(:)/ss2

    qr = QfDeriv(:,4) .sldj. vctr1(:)
    QfDeriv(:,4) = QfDeriv(:,4)-(qr-YSBL(4,n)+YSBL(4,m))*vctr1(:)/ss2

    TFm = GAMMA_NS*YSBL(5,m)/YSBL(1,m); TFn = GAMMA_NS*YSBL(5,n)/YSBL(1,n)
    qr = QfDeriv(:,5) .sldj. vctr1(:)
    QfDeriv(:,5) = QfDeriv(:,5)-(qr-TFn+TFm)*vctr1(:)/ss2
    end subroutine Deriv_Reconstruct