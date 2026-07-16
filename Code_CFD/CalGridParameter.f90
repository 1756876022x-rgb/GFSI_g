
    !计算节点连接的网格单元：节点连接网格单元序号JDLJWGXH(:)，节点连接网格单元编号JDLJWG(:)，可以方便快速查找网格信息
    !计算网格几何信息，并检查有无负体积、负面积；若为粘性流动，计算网格到物面最短距离：(DWMZXJL(m),m=1,WGZS)
    subroutine CalGridParameter
    use MODULE_CFD
    implicit none
    real*8 vctr(2:4),x1,y1,z1,x2,y2,rat,ss
    integer i,j,k,L,m,n,nf,jd,jd2,n1,n2,n3,n4,mf
    integer GrdNodSum,GrdNod(100)
    integer, allocatable :: NIN(:)

    allocate (NIN(0:JDZSZD))    !分配数组

    !计算节点连接的网格
    JDLJWGXH(:) = 0; JDLJWG(:) = 0
    do m = 1,WGZS(WGTSZS)
        !计算网格所有节点
        GrdNodSum = 0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                do i = 1,GrdNodSum  !检查是否已经记录
                    if(MSYJD(jd) == GrdNod(i)) exit
                enddo
                if(i <= GrdNodSum) cycle

                GrdNodSum = GrdNodSum+1 !记录
                GrdNod(GrdNodSum) = MSYJD(jd)
            enddo
        enddo

        do i = 1,GrdNodSum
            JDLJWGXH(GrdNod(i)) = JDLJWGXH(GrdNod(i))+1 !连接的网格数目加1
        enddo
    enddo

    do i = 1,JDZS(WGTSZS)
        JDLJWGXH(i) = JDLJWGXH(i)+JDLJWGXH(i-1) !生成一维数组
    enddo

    NIN(:) = 0
    do m = 1,WGZS(WGTSZS)
        !计算网格所有节点
        GrdNodSum = 0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                do i = 1,GrdNodSum  !检查是否已经记录
                    if(MSYJD(jd) == GrdNod(i)) exit
                enddo
                if(i <= GrdNodSum) cycle

                GrdNodSum = GrdNodSum+1 !记录
                GrdNod(GrdNodSum) = MSYJD(jd)
            enddo
        enddo

        do k = 1,GrdNodSum  !记录连接的网格
            i = GrdNod(k)
            NIN(i) = NIN(i)+1; JDLJWG(JDLJWGXH(i-1)+NIN(i)) = m
        enddo
    enddo


    call CalGridParameter1	                !计算任意网格的几何参数


    if(SSJBS <= DCDDCS) then
        ss = 1.E20
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) == 0) ss = dmin1(ss,WGTJ(m))  !计算网格体积最小值
        enddo
        if(ss < 1.E-20) then
            write(*,*) 'The minimum volume of grid is:',ss
            write(*,*) 'You want to: 0 Stop the cal.; /1 Disable the grid; / 2 Ignore'
            read(*,*) mf    !读取输入

            if(mf == 0) then    !停止计算
                write(*,*) 'You stop this calculation.'
                pause
                stop
            endif

            if(mf == 1) then    !如果体积为0,则标记该网格为不可用
                nf = 0
                do m = 1,WGZS(WGTSZS)
                    if(WGTJ(m) > 1.E-24) cycle
                    nf = nf+1; SFKY_WG(m) = 1
                enddo
                if(nf > 0) write(*,*) 'The grid marked as inactive because of zero volume:',nf
            endif

            if(mf == 2) then    !忽略
                write(*,*) 'You ignore the negative volume mesh.'
                write(*,*) 'So the calculation will continue with this unconventional mesh.'
                pause
            endif
        endif
    endif


    !如果面积为0则该面不可用
    m = 0
    do nf = 1,MZS(WGTSZS)
        if((.slqm. FXSL_MX(:,nf)) > 1.E-20) cycle
        m = m+1; SFKY_M(nf) = 1 !关闭
    enddo
    if(m > 0) write(*,*) 'The face marked as inactive because of zero area:',m

    call CalMinWallDistance()   !计算到物面的最小距离

    !记录输出截面Cp依赖的网格和节点
    NNPCUT(:) = 0; NGCUT(:) = 0
    do n = 1,NCUT
        NGCUT(n) = NGCUT(n-1)
        NNPCUT(n) = NNPCUT(n-1)
        XMAXMINCUT(1,n) = -1.E+10; XMAXMINCUT(2,n) = 1.E+10 !设定初值

        do k = 1,BJZS_WM 
            do m = WGZS_BJ(k-1)+1,WGZS_BJ(k)
                if(SFKY_WG(WG_BJDYWG(m)) /= 0) cycle

                mf = 0
                do j = WGSYJDXH_BJ(m-1)+1,WGSYJDXH_BJ(m)    !边界网格的节点
                    n1 = JD_BJDYJD(WGSYJD_BJ(j))
                    n2 = WGSYJD_BJ(WGSYJDXH_BJ(m-1)+1); if(j < WGSYJDXH_BJ(m)) n2 = WGSYJD_BJ(j+1); n2 = JD_BJDYJD(n2)

                    if(((ZB_JD(3,n1) <= YCUT(n)) .and. (ZB_JD(3,n2) > YCUT(n))) .or. &
                    ((ZB_JD(3,n2) <= YCUT(n)) .and. (ZB_JD(3,n1) > YCUT(n)))) then  !如果界面在两个节点之间
                        if(mf == 0) NGCUT(n) = NGCUT(n)+1
                        NNPCUT(n) = NNPCUT(n)+1
                        if(mf == 0) NPVCUT(1,NGCUT(n)) = NNPCUT(n)
                        if(mf == 1) NPVCUT(2,NGCUT(n)) = NNPCUT(n)
                        NODCUTTONOD(1,NNPCUT(n)) = n1   !记录节点
                        NODCUTTONOD(2,NNPCUT(n)) = n2

                        x1 = ZB_JD(2,n1); y1 = ZB_JD(3,n1)
                        x2 = ZB_JD(2,n2); y2 = ZB_JD(3,n2)
                        rat = (YCUT(n)-y2)/(y1-y2)
                        XMAXMINCUT(1,n) = dmax1(XMAXMINCUT(1,n),rat*x1+(1.-rat)*x2) !计算界面的最大值
                        XMAXMINCUT(2,n) = dmin1(XMAXMINCUT(2,n),rat*x1+(1.-rat)*x2)

                        mf = mf+1
                    endif
                enddo

                if(mf > 2) then     !输出提示
                    write(*,*) 'Some problem in cut lines!!!!!'
                    pause
                endif
            enddo
        enddo
    enddo


    !对截面网格进行重新排序
    do n = 1,NCUT
        MFCUT(n) = 0
        do i = NGCUT(n-1)+2,NGCUT(n)
            jd = NPVCUT(2,i-1)
            n1 = NODCUTTONOD(1,jd); n2 = NODCUTTONOD(2,jd)  !两个节点

            do j = i,NGCUT(n)
                do L = 1,2
                    jd = NPVCUT(L,j)
                    n3 = NODCUTTONOD(1,jd); n4 = NODCUTTONOD(2,jd)
                    if(((n3 == n1) .and. (n4 == n2)) .or. ((n3 == n2) .and. (n4 == n1))) exit   !已经找到
                enddo

                if(L > 2) cycle

                if(L == 2) then   !已经找到
                    jd = NPVCUT(1,j)
                    NPVCUT(1,j) = NPVCUT(2,j); NPVCUT(2,j) = jd
                endif

                jd = NPVCUT(1,i)    !进行交换
                NPVCUT(1,i) = NPVCUT(1,j); NPVCUT(1,j) = jd
                jd = NPVCUT(2,i)
                NPVCUT(2,i) = NPVCUT(2,j); NPVCUT(2,j) = jd

                exit
            enddo

            if(j <= NGCUT(n)) cycle

            !检查截面是否能够闭合
            jd = NPVCUT(1,NGCUT(n-1)+1)
            n3 = NODCUTTONOD(1,jd); n4 = NODCUTTONOD(2,jd)
            if(((n3 == n1) .and. (n4 == n2)) .or. ((n3 == n2) .and. (n4 == n1))) cycle

            MFCUT(n) = 1; exit
        enddo
    enddo
    end subroutine CalGridParameter



    !三角形的面积
    function Area_SJX(x1,y1,x2,y2,x3,y3)
    real*8 Area_SJX
    real*8, intent (in) :: x1,y1,x2,y2,x3,y3

    Area_SJX = x2*y3-y2*x3-x1*y3+x3*y1+x1*y2-y1*x2
    Area_SJX = Area_SJX/2.
    end function Area_SJX


    !四面体的体积
    function Vol_SMT(n1,n2,n3,n4)
    use MODULE_CFD
    implicit none
    real*8 Vol_SMT
    integer, intent (in) :: n1,n2,n3,n4
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3

    a1 = ZB_JD(3,n4)-ZB_JD(3,n1)
    a2 = ZB_JD(3,n4)-ZB_JD(3,n2)
    a3 = ZB_JD(3,n4)-ZB_JD(3,n3)
    b1 = ZB_JD(4,n4)-ZB_JD(4,n1)
    b2 = ZB_JD(4,n4)-ZB_JD(4,n2)
    b3 = ZB_JD(4,n4)-ZB_JD(4,n3)
    c1 = ZB_JD(2,n4)-ZB_JD(2,n1)
    c2 = ZB_JD(2,n4)-ZB_JD(2,n2)
    c3 = ZB_JD(2,n4)-ZB_JD(2,n3)
    Vol_SMT = (c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1))/6.
    end function Vol_SMT


    !四面体的体积
    function Vol_SMT1(x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4)
    implicit none
    real*8 Vol_SMT1    !定义变量
    real*8, intent (in) :: x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3

    a1 = y4-y1; a2 = y4-y2; a3 = y4-y3
    b1 = z4-z1; b2 = z4-z2; b3 = z4-z3
    c1 = x4-x1; c2 = x4-x2; c3 = x4-x3
    Vol_SMT1 = c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1)
    Vol_SMT1 = Vol_SMT1/6.
    end function Vol_SMT1







    !计算到物面最小距离
    subroutine CalMinWallDistance()
    use MODULE_CFD
    implicit none
    integer, allocatable:: M_BJDYM(:),ZMWG(:),ZXJLDYWG(:)   !定义变量
    real*8 s2,ss,dsMin,vctr(2:4)
    integer j,k,m,n,nf,ib,jb,mb,n1,n2,mz,mbMin,ZMWGZS

    !初始化
    allocate (M_BJDYM(WGZS_BJZS),ZMWG(WGZSZD),ZXJLDYWG(WGZSZD))
    M_BJDYM(:) = 0.; ZMWG(:) = 0; ZXJLDYWG(:) = 0

    write(*,*) '  Cal. the minimum distance from the wall.'
    write(*,*) 

    DWMZXJL(:) = 1.E20  !赋初值

    do k = 1,BJZS_WM
        !$OMP PARALLEL NUM_THREADS(JCZS)
        !计算物面网格对应的网格面
        !$OMP DO PRIVATE(m)
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            m = WG_BJDYWG(mb)

            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -k) cycle
                M_BJDYM(mb) = WGSYM(j)  !记录
                exit
            enddo
            if(j > WGSYMXH(m)) write(*,*) 'Maybe err.'
        enddo
        !$OMP END DO

        !形成初始阵面
        !$OMP DO PRIVATE(m,nf)
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            m = WG_BJDYWG(mb); nf = M_BJDYM(mb)

            ZMWG(mb) = m  !记录阵面网格
            ZXJLDYWG(m) = mb
            DWMZXJL(m) = .slqm. (ZB_MX(:,nf)-ZB_GX(:,m))
        enddo
        !$OMP END DO
        !$OMP END PARALLEL
    enddo
    ZMWGZS = WGZS_BJ(BJZS_WM)


    do while(ZMWGZS > 0)    !循环直到阵面网格为0
        n1 = ZMWGZS
        do mz = 1,n1
            m = ZMWG(mz); if(m == 0) exit
            mb = ZXJLDYWG(m); nf = M_BJDYM(mb)
            n2 = 0      !作标记用

            !将阵面中的ZXJLDYWG(m)赋给m没有距离记录的邻居
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                n = WGSYLJ(j); if(n < 0) cycle; if(ZXJLDYWG(n) > 0) cycle

                ZXJLDYWG(n) = mb
                DWMZXJL(n) = .slqm. (ZB_GX(:,n)-ZB_MX(:,nf))

                if(n2 == 0) then  !如果没有记录
                    n2 = 1
                    ZMWG(mz) = n
                else                     !如果已有记录
                    ZMWGZS = ZMWGZS+1
                    ZMWG(ZMWGZS) = n
                endif
            enddo
            if(n2 == 1) cycle

            !从阵面中删除mz
            do n2 = mz,ZMWGZS-1
                ZMWG(n2) = ZMWG(n2+1)
            enddo
            ZMWG(ZMWGZS) = 0
            ZMWGZS = ZMWGZS-1
        enddo
    enddo

    !检查
    do n2 = 1,1000
        s2 = 0
        !$OMP PARALLEL DO  REDUCTION(max: s2) PRIVATE(n,nf,mb,mbMin,ss,dsMin,vctr) NUM_THREADS(JCZS)
        do m = 1,WGZS(WGTSZS)
            dsMin = 1E20; vctr(:) = ZB_GX(:,m)
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)    !从邻居中查找
                n = WGSYLJ(j); if(n < 0) cycle
                mb = ZXJLDYWG(n); if(mb <= 0) cycle
                nf = M_BJDYM(mb)

                ss = .slqm. (vctr(:)-ZB_MX(:,nf)); if(dsMin < ss) cycle
                mbMin = mb; dsMin = ss  !记录
            enddo
            if(dsMin >= DWMZXJL(m)) cycle

            s2 = max(s2, abs(DWMZXJL(m)-dsMin))
            ZXJLDYWG(m) = mbMin !改变记录
            DWMZXJL(m) = dsMin
        enddo
        !$OMP END PARALLEL DO

        if(s2 < 1.E-7) exit
    enddo

    deallocate (M_BJDYM,ZMWG,ZXJLDYWG)
    end subroutine CalMinWallDistance