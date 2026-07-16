!化学反应计算粘性通量项
!赵承熙添加修改
    subroutine ViscousFlux_CBT(nf,flux,flux_CBT)
    use Module_CBT
    use Module_Cmp
    use MODULE_CFD
    implicit none

    integer, intent (in) :: nf  !定义变量
    real*8 Tf,CMu,Ck,TMu,TLMu,TLMu2
    real*8 Txx,Txy,Txz,Tyy,Tyz,Tzz,Qx,Qy,Qz
    real*8 DD(5),DD_CBT(ZFGS),Qf(5+ZFGS),flux(1:5),flux_CBT(ZFGS)
    real*8 QfDeriv(2:4,2:5+ZFGS)   !QfDeriv(:,i)表示变量i的空间导数,2-4为u-v-w,5为T,后面为组分方程的倒数
    real*8 D(ZFGS)                !扩散系数
    integer m,n,kj
    real*8 RhoR
    real*8 RhoDh(2:4),h(ZFGS)
    integer::i,j
    real*8 DQtemp

    !计算面心参数的空间导数
    if(MXDSJSFF == 1) then
        call Deriv_GreenGauss_CBT(nf,QfDeriv)
    else if(MXDSJSFF == 2)then
        call Deriv_Reconstruct_CBT(nf,QfDeriv)
    else
        write(*,*)"Wrong number in MXDSJSFF !! Please chech your parameters"
    endif


    !计算面心参数SOS
    call RECONSTRFACPARA_CBT(nf,Qf)

    RhoR = Vecdot(Qf(6:5+ZFGS),QTCS(1:ZFGS),ZFGS)
    !计算温度
    Tf = Qf(5)/RhoR

    !计算粘性系数和热传导系数

    !!计算层流粘性系数和热传导系数
    call Viscosity_parameter_CBT(Qf,Tf*LLWD,CMu,Ck)
    !无量纲化
    CMu=CMu/LLNXXS
    Ck=Ck/( TzGamma*CKQTCS*LLNXXS )

    if(NXJSLX >= 20) then   
        !计算湍流粘性系数

        !m = MLJWG(1,nf); n = MLJWG(2,nf)
        !TMu = TLNX(m)
        !if(n > 0) then  !有邻居
        !    if(SFKY_WG(n) == 0) TMu = (TLNX(m)+TLNX(n))/2.
        !endif
        !TLMu = CMu+TMu
        !TLMu2 = (CMu/CLPRANDTL+TMu/TLPRANDTL)/(GAMMA_NS-1.)
        write(*,*)"do not have turbulent flow slover!! Please chech your parameters"
        stop
    else
        TLMu=CMu
        TLMu2=Ck
    endif

    !计算组分方程扩散系数
    call Cal_ZF_tranportation(Qf,D,CMu,TMu)
    !D(:)=0.d0

    !计算切应力
    !非对称流动，一般情况下

    if(SFZDC==0)then
        Txx = TLMu*( 4.*QfDeriv(2,2)-2.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
        Tyy = TLMu*(-2.*QfDeriv(2,2)+4.*QfDeriv(3,3)-2.*QfDeriv(4,4))/3.
        Tzz = TLMu*(-2.*QfDeriv(2,2)-2.*QfDeriv(3,3)+4.*QfDeriv(4,4))/3.

    elseif(SFZDC==1)then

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

    !计算RhoDh
    do i=1,ZFGS
        call Enthalpy_calc(i,Tf,h(i))
    enddo
    do i=2,4
        RhoDh(i)=0.d0
        do j=1,ZFGS
            RhoDh(i) = RhoDh(i) +Qf(1)*D(j)*QfDeriv(i,j+5)*h(j)
        enddo
    enddo
    !最后一个组分特殊处理
    
    
     !热通量 
    Qx = TLMu2*QfDeriv(2,5)+RhoDh(2)
    Qy = TLMu2*QfDeriv(3,5)+RhoDh(3)
    Qz = TLMu2*QfDeriv(4,5)+RhoDh(4)

    

    !计算粘性通量
    DD(1) = 0.d0  
    DD(2) = Txx*FXSL_MX(2,nf)+Txy*FXSL_MX(3,nf)+Txz*FXSL_MX(4,nf)
    DD(3) = Txy*FXSL_MX(2,nf)+Tyy*FXSL_MX(3,nf)+Tyz*FXSL_MX(4,nf)
    DD(4) = Txz*FXSL_MX(2,nf)+Tyz*FXSL_MX(3,nf)+Tzz*FXSL_MX(4,nf)
    DD(5) = (Qf(2)*Txx+Qf(3)*Txy+Qf(4)*Txz+Qx)*FXSL_MX(2,nf)    &
    +(Qf(2)*Txy+Qf(3)*Tyy+Qf(4)*Tyz+Qy)*FXSL_MX(3,nf)   &
    +(Qf(2)*Txz+Qf(3)*Tyz+Qf(4)*Tzz+Qz)*FXSL_MX(4,nf)
    !计算组分方程粘性通量
    DD_CBT(1:ZFGS)=Qf(1)* D(1:ZFGS)* ( QfDeriv(2,6:5+ZFGS)*FXSL_MX(2,nf) + QfDeriv(3,6:5+ZFGS)*FXSL_MX(3,nf) + QfDeriv(4,6:5+ZFGS)*FXSL_MX(4,nf))
    !DD_CBT(:)=0.d0
    
    
    !加入面通量项
    do kj = 1,5
        flux(kj) = flux(kj)-DD(kj)/LNS
    enddo
    do kj=1,ZFGS
        flux_CBT(kj) = flux_CBT(kj) -DD_CBT(kj)/LNS
    enddo
    

    end subroutine ViscousFlux_CBT

    
    
    
     !将面及其两侧的网格格心组成控制体,运用Green-Gauss公式求解面心的空间导数QfDeriv
    subroutine Deriv_GreenGauss_CBT(nf,QfDeriv)
    use Module_CBT
    use Module_Cmp
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf
    real*8, external :: Vol_SMT2_CBT
    real*8 Tf,tj,tj2,vctr(2:4)
    real*8 gxzb(2:4),Qgx(5+ZFGS)
    !第一个2:4代表三方向的导数，第二个2:5代表理想气体状态方程和能量方程，最后代表组分质量分数的梯度，特别注意
    real*8 Qf(5),QfZFZL(ZFGS),QfDeriv(2:4,2:5+ZFGS),QfZFBL(ZFGS)
    integer m,n,nd,n1,n2,n3
    integer j,i
    real*8 RhoR

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !计算邻居网格格心坐标gxzb和流场参数Qgx
    if(n < 0) then
        call GhostCell_CBT(nf,gxzb,Qgx)    !计算虚网格格心坐标gxzb和流场参数Qgx(后面参数是组分质量，不是质量分数，需要改变)
        !组分转化为组分质量分数
    else

        if(SFKY_WG(n) == 0) then
            Qgx(1:5) = YSBL(1:5,n)
            Qgx(6:5+ZFGS) = ZFBL(1:ZFGS,n)
        elseif(SFKY_WG(n) /= 0) then
            Qgx(1:5) = YSBL(1:5,m)      !嵌套网格,退化为0阶
            Qgx(6:5+ZFGS) = ZFBL(1:ZFGS,m)
        endif

        gxzb(:) = ZB_GX(:,n)
    endif

    !确保组分密度加和等于总密度
    if(ZFGS>1) Qgx(5+ZFGS)=Qgx(1)-sum(Qgx(6:4+ZFGS))
    !计算组分质量分数
    Qgx(6:5+ZFGS)=Qgx(6:5+ZFGS)/Qgx(1)
    
    QfDeriv(:,:) = 0.
    do nd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        n1 = MSYJD(nd)
        
        if(nd < MSYJDXH(nf)) then
            n2 = MSYJD(nd+1)
        else
            n2 = MSYJD(MSYJDXH(nf-1)+1)
        endif

        !计算m侧------------------------------------------------
        vctr(:) = 0.
        call CrossProduct(ZB_JD(:,n2)-ZB_JD(:,n1),ZB_GX(:,m)-ZB_JD(:,n1),vctr(:))   !面法向
        vctr(:) = vctr(:)/2.

        Qf(:) = (YSBL_JD(:,n1)+YSBL_JD(:,n2)+YSBL(:,m))/3.   !面参数
        do i=1,ZFGS
            QfZFBL(i)= (ZFBL_JD(i,n1)+ZFBL_JD(i,n2)+ZFBL(i,m))/3.
            QfZFZL(i)= (ZFBL_JD(i,n1)/YSBL_JD(1,n1)+ZFBL_JD(i,n2)/YSBL_JD(1,n2)+ZFBL(i,m)/YSBL(1,m))/3.
        enddo
        !保证组分质量分数加和为1
        QfZFZL(ZFGS)=1.0-sum(QfZFZL(1:ZFGS-1))
        
        !计算RouR
        RhoR = Vecdot(QfZFBL(1:ZFGS),QTCS(1:ZFGS),ZFGS)
        !计算温度
        Tf = Qf(5)/RhoR

        QfDeriv(:,2) = QfDeriv(:,2)+Qf(2)*vctr(:)
        QfDeriv(:,3) = QfDeriv(:,3)+Qf(3)*vctr(:)
        QfDeriv(:,4) = QfDeriv(:,4)+Qf(4)*vctr(:)
        QfDeriv(:,5) = QfDeriv(:,5)+Tf*vctr(:)
        do j=1,ZFGS
            QfDeriv(:,j+5) = QfDeriv(:,j+5)+QfZFZL(j)*vctr(:)
        enddo

        !计算n侧
        vctr(:) = 0.
        call CrossProduct(gxzb(:)-ZB_JD(:,n1),ZB_JD(:,n2)-ZB_JD(:,n1),vctr(:))   !面法向
        vctr(:) = vctr(:)/2.

        Qf(1:5) = (YSBL_JD(1:5,n1)+YSBL_JD(1:5,n2)+Qgx(1:5)) / 3.d0   !面参数
        do i=1,ZFGS
            QfZFBL(i)= (ZFBL_JD(i,n1)+ZFBL_JD(i,n2)+Qgx(i+5)*Qgx(1))/3.
            QfZFZL(i)= (ZFBL_JD(i,n1)/YSBL_JD(1,n1)+ZFBL_JD(i,n2)/YSBL_JD(1,n2)+Qgx(i+5))/3.
        enddo
        !保证组分质量分数加和为1
        QfZFZL(ZFGS)=1.0-sum(QfZFZL(1:ZFGS-1))
        
        !计算RouR
        RhoR = Vecdot(QfZFBL(1:ZFGS),QTCS(1:ZFGS),ZFGS)
        !计算温度
        Tf = Qf(5)/RhoR

        QfDeriv(:,2) = QfDeriv(:,2)+Qf(2)*vctr(:)
        QfDeriv(:,3) = QfDeriv(:,3)+Qf(3)*vctr(:)
        QfDeriv(:,4) = QfDeriv(:,4)+Qf(4)*vctr(:)
        QfDeriv(:,5) = QfDeriv(:,5)+Tf*vctr(:)
        do j=1,ZFGS
            QfDeriv(:,j+5) = QfDeriv(:,j+5)+QfZFZL(j)*vctr(:)
        enddo
        
    enddo

    !计算体积
    tj = 0.; tj2 = 0.
    n1 = MSYJD(MSYJDXH(nf-1)+1)
    do nd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1   !第一个四面体
        n2 = MSYJD(nd)
        n3 = MSYJD(nd+1)

        tj = tj-Vol_SMT2_CBT(n1,n2,n3,gxzb)
    enddo

    n1 = MSYJD(MSYJDXH(nf-1)+1)
    do nd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1   !第二个四面体
        n2 = MSYJD(nd)
        n3 = MSYJD(nd+1)

        tj2 = tj2+Vol_SMT2_CBT(n1,n2,n3,ZB_GX(:,m))
    enddo

    tj = tj+tj2; tj = dabs(tj) 
    QfDeriv(:,:) = QfDeriv(:,:)/tj

    
    end subroutine Deriv_GreenGauss_CBT

    
    
    
    
    
    !第四个点为gxzb，返回四面体的体积
    function Vol_SMT2_CBT(n1,n2,n3,gxzb)
    use MODULE_CFD
    implicit none
    real*8 Vol_SMT2_CBT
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
    Vol_SMT2_CBT = (c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1))/6.
    end function Vol_SMT2_CBT
    
    
    
    !赵承熙添加
    !插值计算
    subroutine Deriv_Reconstruct_CBT(nf,QfDeriv)
    use Module_Cmp
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf
    real*8 TFL,TFR,TFm,TFn,ssq,ssf,xtfm,xtfn,qr,qrm,qrn,ss2,Lv
    real*8 vctr1(2:4),vctr2(2:4),QfDeriv(2:4,2:5+ZFGS)
    integer m,n,n1,n2,i
    real*8 RhoR
    real*8 ZLFSm,ZLFSn

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    QfDeriv(:,2:4) = QTIDU(:,2:4,m)
    QfDeriv(:,5) = TTIDU(:,m)
    QfDeriv(2:4,6:5+ZFGS) = ZLFSTIDU(2:4,1:ZFGS,m)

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
    QfDeriv(2:4,6:5+ZFGS) = ZLFSTIDU(2:4,1:ZFGS,m)+ss2*ZLFSTIDU(2:4,1:ZFGS,n)   !
    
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

    !计算RouR
    RhoR = Vecdot(ZFBL(1:ZFGS,m),QTCS(1:ZFGS),ZFGS)
    !计算温度
    TFm = YSBL(5,m)/RhoR
    !计算RouR
    RhoR = Vecdot(ZFBL(1:ZFGS,n),QTCS(1:ZFGS),ZFGS)
    !计算温度
    TFn = YSBL(5,n)/RhoR
    qr = QfDeriv(:,5) .sldj. vctr1(:)
    QfDeriv(:,5) = QfDeriv(:,5)-(qr-TFn+TFm)*vctr1(:)/ss2
    
    do i=6,5+ZFGS
        qr = QfDeriv(2:4,i) .sldj. vctr1(2:4)
        ZLFSm = ZFBL(i-5,m)/YSBL(1,m)
        ZLFSn = ZFBL(i-5,n)/YSBL(1,n)
        QfDeriv(2:4,i) = QfDeriv(2:4,i)-(qr-ZLFSn+ZLFSm)*vctr1(2:4)/ss2
    enddo
    

    end subroutine Deriv_Reconstruct_CBT