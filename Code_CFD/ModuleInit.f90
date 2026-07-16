

    !读取计算信息和网格信息,部分变量需要初始化
    subroutine Init_ReadCalInfo
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 Pai,LMax,vctr(2:4),Height2LNS   !定义变量
    integer i,j,k,m,n,nf,kj,j2
    integer GrdNodSum,GrdNod(100)
    character*100 k_string,Force_BJ,tail,head !ZCX

    !write(*,*) '  Read the information of grid and calculation .......'
    write(*,*) '  Init pre calculation info .......'

    !一些基本常数
    GAMMA_NS = 1.40
    CLPRANDTL = 0.72
    TLPRANDTL = 0.9
    Pai = acos(-1.)     !常数pi
    SCYZ_GS = 1; SCYZ_JACOB = 1
    do i = 1,NCUT
        YCUT(i) = MXZC*YCUT(i)
    enddo
    XZQCS_VENK = XZQCS_VENK*CKCD   !计算Venkatakrishnan限制器的量级

    !施加一些基本控制
    if(SFYCL == 1) YFGSLX = 10 !预处理只能使用Roe格式
    if(ZLMX_TL > 1) ZLMX_TL = 1
    if(NXJSLX < 30) ZLMX_TL = 0        !转捩模型只适用于K-Omega模型
    YFPZCG = max(YFPZCG,1)
    YFPZCGJD = 1

    !迎角,侧滑角
    LLYJ = LLYJ*Pai/180.    !迎角转换为弧度
    LLCHJ = LLCHJ*Pai/180.  !侧滑角转换为弧度

    !马赫数渐增
    LLMHS0 = LLMHS
    if(SFXS /= 0) MHSJZ = 0
    if(MHSJZ /= 0) LLMHS = MHSCC
    UVW_inf(1:3) = (/LLMHS*cos(LLCHJ)*cos(LLYJ),-LLMHS*sin(LLCHJ),LLMHS*cos(LLCHJ)*sin(LLYJ)/)

    !雷诺数
    if(LNS <= 0) then
        LNS = Height2LNS(-LNS,LLMHS0)
        write(*,*) '     Reynold number is ',LNS * CKCD,' based on CKCD.'
    else
        LNS = LNS / CKCD
    endif
    LNS = LNS/LLMHS         !来流音速无量纲则Ma/Re总是一起出现,故本程序中的雷诺数实为Re/Ma

    !记录初始参数
    NXJSLX0 = NXJSLX
    YFGSLX0 = YFGSLX
    YFPZCG0 = YFPZCG        !记录初值
    YFPZCGJD0 = YFPZCGJD
    MXDSJSFF0 = MXDSJSFF
    ZDCZ_E = 100.

    !限制参数和残值参数
    RUMIN = 1.E-6; RUMAX = 1.E+6
    PMIN = 1.E-5; PMAX = 1.E+6
    CFL_TL = CFL_NS/CFL_TL
    ZDCZ_SA = 1.; PJCZ_SA = 1.; PJCZ_SA2 = 1.   !赋初值
    ZDCZ_K = 1.; PJCZ_K = 1.; PJCZ_K2 = 1.
    ZDCZ_W = 1.; PJCZ_W = 1.; PJCZ_W2 = 1.

    if(KJWS == 2) ZB_JD(4,:) = 0
    allocate(WGZS0(0:WGTSZS)); WGZS0(:) = WGZS(:)   !分配空间并初始化

    !计算邻居
    !找邻居过程：对于每个体网格m循环 -> 循环体网格m的每个面序号j ->
    ! -> 用网格所有面数组WGSYM(j)找面连接网格序号nf=WGSYM(j) ->
    ! -> 则体网格m的第j个面的邻居为MLJWG(1,nf)或MLJWG(2,nf)其中之一，且不等于m的网格编号
    WGSYLJ(:) = 0
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            WGSYLJ(j) = MLJWG(1,nf)
            if(m == MLJWG(1,nf)) WGSYLJ(j) = MLJWG(2,nf)    !不能是本身
        enddo
    enddo

    !标记面
    do nf = 1,MZS(WGTSZS)
        if(SFKY_M(nf) /= 0) cycle
        if((MLJWG(1,nf) == 0) .or. (MLJWG(2,nf) == 0)) then
            SFKY_M(nf) = 1     !关闭面
            cycle
        endif

        if(MLJWG(2,nf) < 0) then
            if(SFKY_WG(MLJWG(1,nf)) /= 0) SFKY_M(nf) = 1     !关闭面
        else
            if((SFKY_WG(MLJWG(1,nf)) /= 0) .and. (SFKY_WG(MLJWG(2,nf)) /= 0)) SFKY_M(nf) = 1
        endif
    enddo

    call BoundaryGridTreat2()  !获取边界信息

    !初始化变量
    !气动力参数
    allocate (LTLXS_P(2:4,BJZS_WM),LTLJXS_P(2:4,BJZS_WM),LTLXS_F(2:4,BJZS_WM),LTLJXS_F(2:4,BJZS_WM))
    LTLXS_P(:,:) = 0.; LTLJXS_P(:,:) = 0.; LTLXS_F(:,:) = 0.; LTLJXS_F(:,:) = 0.

    !NS方程的参数
    if(.not. allocated(YSBL)) then
        allocate (YSBL(5,WGZSZD))
        YSBL(:,:) = 0.
    endif

    allocate(YSBL_JD(5,JDZSZD))
    YSBL_JD(:,:) = 0.   !; YSBL_ML(:,:) = 0.; YSBL_MR(:,:) = 0.
    allocate (CZ_NS(5,WGZSZD),GGBL(5,WGZSZD),XZQ(5,WGZSZD))
    CZ_NS(:,:) = 0.; GGBL(:,:) = 0.; XZQ(:,:) = 0.
    allocate (ZDTZZH_MX(MZSZD),DDSJBC(WGZSZD))      !分配空间
    ZDTZZH_MX(:) = 0.; DDSJBC(:) = 0.
    allocate (QTIDU(2:4,5,WGZSZD),TTIDU(2:4,WGZSZD))
    QTIDU(:,:,:) = 0.; TTIDU(:,:) = 0.

    if(SJTJFF == 0) then  !记录初始守恒变量,(仅Runge-Kutta法使用)
        allocate (SHBL0(5,WGZSZD)); SHBL0(:,:) = 0.
    endif

    !湍流模型的参数
    if((NXJSLX >= 20) .and. (NXJSLX < 100)) then  !记录湍流粘性
        allocate (TLNX(WGZSZD),WQD(WGZSZD))
        TLNX(:) = 0.; WQD(:) = 0.
        if((NXJSLX > 21) .and. (NXJSLX /= 30) .and. (NXJSLX /= 31)) then    !SST模型
            allocate (DELTMAX(WGZSZD),YBLM(WGZSZD)); DELTMAX(:) = 0.; YBLM(:) = 0.
        endif
        if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then !转捩模型
            if(.not. allocated (YBLM)) then
                allocate (YBLM(WGZSZD)); YBLM(:) = 0.
            endif
        endif
    endif

    !SA模型的参数
    if((NXJSLX >= 20) .and. (NXJSLX < 30)) then
        if(.not. allocated(VC)) then
            allocate (VC(WGZSZD)); VC(:) = 0.
        endif

        CT3_SA = 1.2000; CT4_SA = 0.5000    !SA湍流模型的一些参数
        CB1_SA = 0.1355; CB2_SA = 0.62200
        SIGMASA = 2./3.; CV1_SA = 7.100
        KAPPA_SA = 0.41000; CW2_SA = 0.3000; CW3_SA = 2.000
        VCFLOW = 1.341946
    endif

    !KW模型的参数
    if((NXJSLX >= 30) .and. (NXJSLX < 40)) then
        if(.not. allocated(KWT)) then
            allocate (KWT(2,WGZSZD)); KWT(:,:) = 0.
        endif

        allocate (KWT_JD(2,JDZSZD)); KWT_JD(:,:) = 0.

        SIGMAK1 = 0.8500; if(NXJSLX == 30) SIGMAK1 = 0.500  !SST的常数
        SIGMAK2 = 1.000; SIGMAW1 = 0.50000; SIGMAW2 = 0.85600
        BETA1_KW = 0.07500; BETA2_KW = 0.0828000; CMU_KW = 0.09000
        A1_KW = 0.3100; BETAS_KW = 0.0900; KAPPA_KW = 0.4100

        ALPHA1_KW = BETA1_KW/BETAS_KW-SIGMAW1*KAPPA_KW*KAPPA_KW/(dsqrt(CMU_KW))
        ALPHA2_KW = BETA2_KW/BETAS_KW-SIGMAW2*KAPPA_KW*KAPPA_KW/(dsqrt(CMU_KW))
    endif

    !转捩模型参数
    if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then
        if(.not. allocated(GAMMAT)) then
            allocate (GAMMAT(WGZSZD))
            GAMMAT(:) = 0.;
        endif

        if(.not. allocated(RETHETA2)) then
            allocate (RETHETA2(WGZSZD));  RETHETA2(:) = 0.
        endif

        C_THETAT = 0.03; SIGMA_THETAT = 2.  !转捩模型的常数
        C_E1 = 1.; C_A1 = 2.; C_E2 = 50.; C_A2 = 0.06; SIGMA_F = 1.
    endif

    if((SJTJFF == 20) .or. (SJTJFF == 22)) then    !存储Jacob的SGS
        allocate (AJACOB(5,5,WGSYMXHZD)); AJACOB(:,:,:) = 0.
    endif


    !非定常流场参数, 这些参数将会在内存中一致保留，UAS3D执行结束后不会释放退出
    if((SFXS == 0 .and. SSJBS == DCDDCS-1) .or. (SFXS /= 0 .and. SSJBS == SSJBS0+1)) then
        if(.not. allocated(YSBL1)) then
            allocate (YSBL1(5,WGZSZD)); YSBL1(:,:) = 0.; 
        endif

        if(.not. allocated(WGTJ1)) then
            allocate (WGTJ1(WGZSZD)); WGTJ1(:) = 0.
        endif

        if(.not. allocated(YSBL2)) then
            allocate (YSBL2(5,WGZSZD)); YSBL2(:,:) = 0.
        endif

        if(.not. allocated(WGTJ2)) then
            allocate (WGTJ2(WGZSZD)); WGTJ2(:) = 0.
        endif

        if(.not. allocated(VGRDNOD)) then
            allocate (VGRDNOD(2:4,JDZSZD))    !分配空间
            VGRDNOD(:,:) = 0.; 
        endif

        if(.not. allocated(ZB_JD1)) then
            allocate (ZB_JD1(2:4,JDZSZD))    !分配空间
            ZB_JD1(:,:) = 0.
        endif

        if(.not. allocated(ZB_JD2)) then
            allocate (ZB_JD2(2:4,JDZSZD))    !分配空间
            ZB_JD2(:,:) = 0.
        endif

        !SA
        if((NXJSLX >= 20) .and. (NXJSLX < 30)) then
            if(.not. allocated(VC1)) then
                allocate (VC1(WGZSZD))    !分配空间
                VC1(:) = 0.
            endif

            if(.not. allocated(VC2)) then
                allocate (VC2(WGZSZD))    !分配空间
                VC2(:) = 0.
            endif
        endif

        !SST
        if((NXJSLX >= 30) .and. (NXJSLX < 40)) then
            if(.not. allocated(KWT1)) then
                allocate (KWT1(2,WGZSZD))    !分配空间
                KWT1(:,:) = 0.
            endif

            if(.not. allocated(KWT2)) then
                allocate (KWT2(2,WGZSZD))    !分配空间
                KWT2(:,:) = 0.
            endif
        endif

        !转捩模型
        if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then
            if(.not. allocated(GAMMAT1)) then
                allocate (GAMMAT1(WGZSZD))    !分配空间
                GAMMAT1(:) = 0.
            endif

            if(.not. allocated(RETHETA21)) then
                allocate (RETHETA21(WGZSZD))    !分配空间
                RETHETA21(:) = 0.
            endif

            if(.not. allocated(GAMMAT2)) then
                allocate (GAMMAT2(WGZSZD))    !分配空间
                GAMMAT2(:) = 0.
            endif

            if(.not. allocated(RETHETA22)) then
                allocate (RETHETA22(WGZSZD))    !分配空间
                RETHETA22(:) = 0.
            endif
        endif
    endif


    !后处理参数
    allocate (NPVCUT(2,100000),NODCUTTONOD(2,100000))
    NPVCUT(:,:) = 0; NODCUTTONOD(:,:) = 0
    allocate (MFCUT(NCUT),NGCUT(0:NCUT),NNPCUT(0:NCUT))
    allocate (XMAXMINCUT(2,NCUT))


    if((NXJSLX >= 30) .and. (NXJSLX < 40)) then !SST模型
        LMax = 0.; vctr(:) = 0.
        do i = 1,JDZS(WGTSZS)
            vctr(2) = dmax1(vctr(2),ZB_JD(2,i))
            vctr(3) = dmax1(vctr(3),ZB_JD(3,i))
            vctr(4) = dmax1(vctr(4),ZB_JD(4,i)) !坐标的最大值
        enddo
        do i = 1,JDZS(WGTSZS)
            LMax = dmax1(LMax,vctr(2)-ZB_JD(2,i))
            LMax = dmax1(LMax,vctr(3)-ZB_JD(3,i))
            LMax = dmax1(LMax,vctr(4)-ZB_JD(4,i)) !空间的最大值
        enddo

        KWFLOW(2) = 3.*LLMHS/LMax/LNS !1 <= C1 <= 10
        KWFLOW(1) = KWFLOW(2)*TLCLB_TL
        if((ZLMX_TL == 0) .and. (TLCLB_TL > 0.01)) then
            KWFLOW(1) = KWFLOW(2)/100.  !2 <= C2 <= 5
            write(*,*) 'The given Mut/Mu is larger than 0.01, so it is reduced.'
        endif

        if((ZLMX_TL == 1) .or. (ZLMX_TL == 2)) then !转捩计算
            KWFLOW(1) = TU0_TL*LLMHS/100.
            KWFLOW(1) = KWFLOW(1)*KWFLOW(1)*1.5000000
            KWFLOW(2) = KWFLOW(1)/TLCLB_TL
        endif
    endif

    open(3000,file = './Output/Residual.plt')   !打开残值文件

    ! 添加是否发生化学反应的判断
    if(NXJSLX0 < 10) then
        if(SFHXFY==0) then
            write(3000,*) 'variables=Steps,Av_Rou,Av_E,Max_Rho,Max_E,Time'
        else
            write(3000,*) 'variables=Steps,Av_Rou,Av_E,Max_Rho,Max_E,,Max_Rhoi,Time'
        endif
    endif
    if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) write(3000,*)  &
    'variables=Steps,Av_Rho,Av_E,Av_SA,Max_Rho,Max_E,Max_SA,Time'
    if((ZLMX_TL == 0) .and. (NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) write(3000,*)  &
    'variables=Steps,Av_Rho,Av_E,Av_K,Av_W,Max_Rho,Max_E,Max_K,Max_W,Time'  !头文件
    if((ZLMX_TL == 1) .and. (NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) write(3000,*)  &
    'variables=Steps,Av_Rho,Av_E,Av_K,Av_W,Av_Gama,Av_Re,Max_Rho,Max_E,Time'
    if((ZLMX_TL == 2) .and. (NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) write(3000,*)  &
    'variables=Steps,Av_Rho,Av_E,Av_K,Av_W,Av_Gama,Max_Rho,Max_E,Max_Gama,Time'

    !Modified by ZCX
    !输出构型气动力头文件
    open(4000,file = './Output/Force.plt')
    if(NXJSLX == 0) write(4000,*) 'variables=Steps,CL,CD,CC,CM'
    if(NXJSLX > 0) write(4000,*) 'variables=Steps,CL,CD,CC,CM,CDP,CDF'
    close(4000)

    !输出各部件气动力系数头文件
    head='./Output/Force_BJ_'
    tail='.plt'
    do k=1,BJZS_WM
        write(k_string,"(I2)")k
        k_string=adjustl(k_string)
        Force_BJ = trim(head)//trim(k_string)//trim(tail)
        open(40,file=Force_BJ,status='replace')
        if(NXJSLX == 0) write(40,*) 'variables=Steps,CL,CD,CC,CM'
        if(NXJSLX > 0) write(40,*) 'variables=Steps,CL,CD,CC,CM,CDP,CDF'
        close(40)
    enddo

    open(1,file = './Output/CompInfo.dat',position = 'append')
    write(1,111) LLMHS,LNS*LLMHS,LLYJ*180./Pai,LLCHJ*180./Pai
111 format(/2X,'Mach Number =',F7.4,2X,'Renolds Number =',E13.6,2X,'Angle of attack = ',F9.5,'Angle of Side-Slip = ',F9.5)
    write(1,113) DDZS_NS,SLBZ_NS
113 format(2X,'Maximum step =',I8,2X,'Precision of convergence =',E13.6)
    write(1,"(2X,'CFL =',F13.6,2X,'Temperature of freestream =',F10.3)") CFL_NS,LLWD
    write(1,*)

    write(*,*)
    write(*,*) '  ****************'
    write(*,*) '  Attention:'

    write(*,*) '  The Arbitrary Topology Grid is Used.'
    write(1,*) '  The Arbitrary Topology Grid is Used.'

    if(YFGSLX == 0) write(*,*) '  Inviscid Flux is Calculated by Central Scheme.'
    if(YFGSLX == 0) write(1,*) '  Inviscid Flux is Calculated by Central Scheme.'
    if(YFGSLX == 10) write(*,*) '  Inviscid Flux is Calculated by Roe Scheme.'
    if(YFGSLX == 10) write(1,*) '  Inviscid Flux is Calculated by Roe Scheme.'
    if(YFGSLX == 11) write(*,*) '  Inviscid Flux is Calculated by Roe+Enthalpy Fixed Scheme.'
    if(YFGSLX == 11) write(1,*) '  Inviscid Flux is Calculated by Roe+Enthalpy Fixed Scheme.'
    if(YFGSLX == 20) write(*,*) '  Inviscid Flux is Calculated by Steger-Warming Scheme.'
    if(YFGSLX == 20) write(1,*) '  Inviscid Flux is Calculated by Steger-Warming Scheme.'
    if(YFGSLX == 21) write(*,*) '  Inviscid Flux is Calculated by Hanel&Van Leer Scheme.'
    if(YFGSLX == 21) write(1,*) '  Inviscid Flux is Calculated by Hanel&Van Leer Scheme.'
    if(YFGSLX == 30) write(*,*) '  Inviscid Flux is Calculated by AUSM+ Scheme.'
    if(YFGSLX == 30) write(1,*) '  Inviscid Flux is Calculated by AUSM+ Scheme.'
    if(YFGSLX == 31) write(*,*) '  Inviscid Flux is Calculated by AUSM+up Scheme.'
    if(YFGSLX == 31) write(1,*) '  Inviscid Flux is Calculated by AUSM+up Scheme.'
    if(YFGSLX == 32) write(*,*) '  Inviscid Flux is Calculated by AUSMPW+ Scheme.'
    if(YFGSLX == 32) write(1,*) '  Inviscid Flux is Calculated by AUSMPW+ Scheme.'
    if(YFGSLX == 40) write(*,*) '  Inviscid Flux is Calculated by HLLE Scheme.'
    if(YFGSLX == 40) write(1,*) '  Inviscid Flux is Calculated by HLLE Scheme.'
    if(YFGSLX == 41) write(*,*) '  Inviscid Flux is Calculated by HLLC Scheme.'
    if(YFGSLX == 41) write(1,*) '  Inviscid Flux is Calculated by HLLC Scheme.'
    if(YFGSLX == 50) write(*,*) '  Inviscid Flux is Calculated by HLLE&Roe Scheme.'
    if(YFGSLX == 50) write(1,*) '  Inviscid Flux is Calculated by HLLE&Roe Scheme.'
    if(YFGSLX == 51) write(*,*) '  Inviscid Flux is Calculated by HLLE&HLLC Scheme.'
    if(YFGSLX == 51) write(1,*) '  Inviscid Flux is Calculated by HLLE&HLLC Scheme.'

    if(YFPZCG == 1) write(*,*) '  Calculation is first order.'
    if(YFPZCG == 1) write(1,*) '  Calculation is first order.'

    if(YFPZCG == 2) write(*,*) '  Reconstruction Method is Wang`s.'
    if(YFPZCG == 2) write(1,*) '  Reconstruction Method is Wang`s.'
    if(YFPZCG == 3) write(*,*) '  Reconstruction Method for is Face Based Green-Gauss.'
    if(YFPZCG == 3) write(1,*) '  Reconstruction Method for is Face Based Green-Gauss.'
    if(YFPZCG == 4) write(*,*) '  Reconstruction Method for is Node Based Green-Gauss.'
    if(YFPZCG == 4) write(1,*) '  Reconstruction Method for is Node Based Green-Gauss.'
    if(YFPZCG == 5) write(*,*) '  Reconstruction Method for is Face Neibs Based LS.'
    if(YFPZCG == 5) write(1,*) '  Reconstruction Method for is Face Neibs Based LS.'
    if(YFPZCG == 6) write(*,*) '  Reconstruction Method for is Node Neibs Based LS.'
    if(YFPZCG == 6) write(1,*) '  Reconstruction Method for is Node Neibs Based LS.'
    if((YFPZCG > 20) .and. (YFPZCG < 40)) write(*,*) '  Calculation is Third Order.'
    if((YFPZCG > 20) .and. (YFPZCG < 40)) write(1,*) '  Calculation is Third Order.'

    if(NXJSLX > 0) then
        if(MXDSJSFF == 1) write(*,*) '  Viscous Flux is Calculated by Face-Centered Green-Gauss.'
        if(MXDSJSFF == 1) write(1,*) '  Viscous Flux is Calculated by Face-Centered Green-Gauss.'
        if(MXDSJSFF == 2) write(*,*) '  Viscous Flux is Calculated by Weighted Neighbor`s.'
        if(MXDSJSFF == 2) write(1,*) '  Viscous Flux is Calculated by Weighted Neighbor`s.'
    endif

    if(SJTJFF == 0) write(*,*) '  Time Marching Method is Runge-Kutta.'
    if(SJTJFF == 0) write(1,*) '  Time Marching Method is Runge-Kutta.'
    if(SJTJFF == 20) write(*,*) '  Time Marching Method is LU-SGS with Jacobian Save.'
    if(SJTJFF == 20) write(1,*) '  Time Marching Method is LU-SGS with Jacobian Save.'
    if(SJTJFF == 21) write(*,*) '  Time Marching Method is LU-SGS with Jacobian Free.'
    if(SJTJFF == 21) write(1,*) '  Time Marching Method is LU-SGS with Jacobian Free.'
    if(SJTJFF == 22) write(*,*) '  Time Marching Method is Sym-GS with Jacobian Save.'
    if(SJTJFF == 22) write(1,*) '  Time Marching Method is Sym-GS with Jacobian Save.'
    if(SJTJFF == 23) write(*,*) '  Time Marching Method is Sym-GS with Jacobian Free.'
    if(SJTJFF == 23) write(1,*) '  Time Marching Method is Sym-GS with Jacobian Free.'
    if(SJTJFF == 30) write(*,*) '  Time Marching Method is Sym-GS with 2nd Jacob.'
    if(SJTJFF == 30) write(1,*) '  Time Marching Method is Sym-GS with 2nd Jacob.'
    write(*,*) '  ****************'
    write(*,*)
    close(1)
    end subroutine Init_ReadCalInfo




    !获取边界信息,注意:将物面边界放在前面,对称面边界放在最后
    !获取边界信息. 定义-1至-99为物面边界,定义-101至-199为远场边界,定义-201至-299为对称面边界
    !统计边界信息：边界个数，边界网格总数，边界节点总数，对边界数组进行初始化；并读入边界信息，对边界网格节点进行重排序
    subroutine BoundaryGridTreat2()
    use MODULE_CFD
    implicit none
    integer i,j,k,m,jd,mb,ib,jb,nf,nn,L1    !定义变量
    integer BJZS2,WGZS_BJ2,iWGSYJDXH_BJ2,WGZS_BJ20
    integer GrdNodSum,GrdNod(100)
    integer, allocatable :: iWGSX_BJ(:),NIN(:)

    write(*,*) '  Treat the boundary grid.........'

    !计算边界及网格数目--------------------------
    WGZS_BJ2 = 0; iWGSYJDXH_BJ2 = 0    !赋初值

    !物面, 内边界编号必须从-1开始连续编号，否则此处内边界总数计算不正确
    k = 0; BJZS = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2
        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -k) cycle
                WGZS_BJ2 = WGZS_BJ2+1    !边界网格数目+1
                iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
        enddo
        if(WGZS_BJ20 == WGZS_BJ2) exit    !查找完毕
    enddo
    BJZS = BJZS-1; BJZS_WM = BJZS

    !远场, 远场边界编号必须从-101开始连续编号，否则此处远场边界总数计算不正确
    k = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2
        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -100-k) cycle
                WGZS_BJ2 = WGZS_BJ2+1    !边界网格数目+1
                iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
        enddo
        if(WGZS_BJ20 == WGZS_BJ2) exit  !查找完毕
    enddo
    BJZS = BJZS-1

    !对称面, 对称面边界编号必须从-201开始连续编号，否则此处对称面边界总数计算不正确
    k = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2
        do m = 1,WGZS(WGTSZS)  !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -200-k) cycle
                WGZS_BJ2 = WGZS_BJ2+1   !边界网格数目+1
                iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
        enddo
        if(WGZS_BJ20 == WGZS_BJ2) exit    !查找完毕
    enddo
    BJZS = BJZS-1


    !初始化
    BJZS2 = BJZS
    allocate (iWGSX_BJ(BJZS2),JDZS_BJ(0:BJZS2),WGZS_BJ(0:BJZS2))
    iWGSX_BJ(:) = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0
    allocate (WGSYJDXH_BJ(0:WGZS_BJ2),WGSYJD_BJ(iWGSYJDXH_BJ2))    !分配空间
    WGSYJDXH_BJ(:) = 0; WGSYJD_BJ(:) = 0
    allocate (WG_BJDYWG(WGZS_BJ2)); WG_BJDYWG(:) = 0
    allocate (NIN(iWGSYJDXH_BJ2)); NIN(:) = 0

    if(WGZSZD < WGZS_BJ2) then   !对于特殊情况
        deallocate (JDLJWGXH,JDLJWG)
        allocate (JDLJWGXH(0:iWGSYJDXH_BJ2),JDLJWG(iWGSYJDXH_BJ2))
        JDLJWGXH(:) = 0; JDLJWG(:) = 0
    endif


    !处理边界信息
    BJZS = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0; WGSYJDXH_BJ(:) = 0    !赋初值
    !处理物面网格
    if(SSJBS < 0) write(*,*) '  Treat the wall.' !边界信息：边界网格编号WG_BJDYWG()，边界节点编号WGSYJD_BJ()
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit   !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)   !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1    !网格数目+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

                do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)   !循环节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
        enddo   !循环所有网格

        if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        iWGSX_BJ(BJZS) = -k
    enddo
    BJZS = BJZS-1


    !处理远场网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit   !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)    !循环所有的网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -100-k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1   !网格数目+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

                do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)   !循环节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
        enddo   !循环所有的网格

        if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        iWGSX_BJ(BJZS) = -100-k
    enddo
    BJZS = BJZS-1


    !处理对称面网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit   !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)  !循环所有的网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -200-k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1   !网格数目+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

                do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)    !循环节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
        enddo   !循环所有的网格

        if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        iWGSX_BJ(BJZS) = -200-k
    enddo
    BJZS = BJZS-1


    !对节点进行重新编号
    !对边界节点建立局部的编号，从1开始。
    if(SSJBS < 0) write(*,*) '  Reorder the boundary grid.'
    JDZS_BJ(0) = 0; JDLJWGXH(:) = 0 !变量借用,用于记录对应关系
    do k = 1,BJZS
        JDZS_BJ(k) = JDZS_BJ(k-1); JDLJWG(:) = 0
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)    !循环所有的边界网格
            do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
                ib = WGSYJD_BJ(jb); if(JDLJWG(ib) > 0) cycle

                JDZS_BJ(k) = JDZS_BJ(k)+1    !节点数目+1
                JDLJWGXH(JDZS_BJ(k)) = ib
                JDLJWG(ib) = JDZS_BJ(k)
            enddo
        enddo   !循环所有的边界网格

        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)   !循环所有的边界网格
            do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
                ib = WGSYJD_BJ(jb)
                WGSYJD_BJ(jb) = JDLJWG(ib)
            enddo
        enddo   !循环所有的边界网格
    enddo


    JDZS_BJZS = JDZS_BJ(BJZS)
    allocate (JD_BJDYJD(JDZS_BJZS)); JD_BJDYJD(:) = 0   !分配空间
    do i = 1,JDZS_BJ(BJZS)
        JD_BJDYJD(i) = JDLJWGXH(i)
    enddo

    WGZS_BJZS = WGZS_BJ(BJZS)    !重新赋值
    WGSYJDXH_BJZS = WGSYJDXH_BJ(WGZS_BJ(BJZS))


    !释放内存
    deallocate (iWGSX_BJ,NIN)
    end subroutine BoundaryGridTreat2
