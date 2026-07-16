

    !将边界网格面上的悬点删除
    !mb---面网格编号,GrdNodSum---面网格节点总数(4)，GrdNod----面网格节点
    subroutine HanNodDel_bj2(mb,GrdNodSum,GrdNod)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: mb  !定义变量
    real*8 dS,vctr1(2:4),vctr2(2:4)
    integer j,kj,jd_dq,jd_q,jd_h
    integer GrdNodSum,GrdNod(100)


    GrdNodSum = WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1)   !节点数目
    if(GrdNodSum <= 4) then
        GrdNod(1:GrdNodSum) = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1 : WGSYJDXH_BJ(mb))
        if(GrdNodSum == 3) GrdNod(4) = GrdNod(1)
        GrdNodSum = 4
        return
    endif


    !如果面上有五个节点
    GrdNodSum = 0
    do j = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
        jd_dq = WGSYJD_BJ(j); jd_dq = JD_BJDYJD(jd_dq)

        !前一节点
        if(j > WGSYJDXH_BJ(mb-1)+1) then
            jd_q = WGSYJD_BJ(j-1)
        else
            jd_q = WGSYJD_BJ(WGSYJDXH_BJ(mb))
        endif
        jd_q = JD_BJDYJD(jd_q)

        !后一节点
        if(j < WGSYJDXH_BJ(mb)) then
            jd_h = WGSYJD_BJ(j+1)
        else
            jd_h = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1)
        endif
        jd_h = JD_BJDYJD(jd_h)

        vctr1(:) = ZB_JD(:,jd_q)-ZB_JD(:,jd_dq); dS = .slqm. vctr1(:); vctr1(:) = vctr1(:)/dS
        vctr2(:) = ZB_JD(:,jd_dq)-ZB_JD(:,jd_h); dS = .slqm. vctr2(:); vctr2(:) = vctr2(:)/dS
        dS = .slqm. (vctr1(:)-vctr2(:)); if(dS < 1.E-2) cycle      !将当前点删除

        GrdNodSum = GrdNodSum+1; if(GrdNodSum > 4) exit
        GrdNod(GrdNodSum) = WGSYJD_BJ(j)
    enddo

    if(GrdNodSum == 2) then !线段
        GrdNodSum = 4; GrdNod(3) = GrdNod(2); GrdNod(4) = GrdNod(1)
    endif

    if(GrdNodSum == 3) then !三角形
        GrdNodSum = 4; GrdNod(4) = GrdNod(1)
    endif
    end subroutine HanNodDel_bj2



    !删除单元上的悬点,默认悬点是共线的
    !m--网格编号，GrdNodSum---底面节点数（4）,GrdNod-----删除选点之后网格点
    subroutine ReGrid3D2(m,GrdNodSum,GrdNod)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m       !定义变量
    real*8 dS,vctr1(2:4),vctr2(2:4)
    integer i,j,k,nf,i2,i3,jd,n1,n2,nn,na,nb,nc,nd
    integer GrdNodSum,GrdNod(100)       !GrdNod网格的节点
    integer SidSum,SidNod(2,100),SidSum2,SidNod2(2,100),SidDel(100),NodDelSum,NodDel(100)       !SidNod边连接节点,SidDel删除的边,NodDel删除的节点

    !统计边
    SidSum = 0; SidNod(:,:) = 0
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)     !循环面节点
            n1 = MSYJD(jd)

            if(jd < MSYJDXH(nf)) then
                n2 = MSYJD(jd+1)
            else
                n2 = MSYJD(MSYJDXH(nf-1)+1)
            endif
            
            if(n1 > n2) then      !交换
                nn = n1; n1 = n2; n2 = nn
            endif

            do i2 = 1,SidSum
                if((n1 == SidNod(1,i2)) .and. (n2 == SidNod(2,i2))) exit
            enddo
            if(i2 <= SidSum) cycle

            SidSum = SidSum+1       !记录
            SidNod(1,SidSum) = n1; SidNod(2,SidSum) = n2
        enddo
    enddo

    !如果是四面体
    if(SidSum == 6) then
        j = WGSYMXH(m-1)+1; nf = WGSYM(j)
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            GrdNod(jd-MSYJDXH(nf-1)) = MSYJD(jd)    !记录
        enddo
        GrdNod(4) = GrdNod(3)

        j = WGSYMXH(m); nf = WGSYM(j)
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            do i = 1,3
                if(GrdNod(i) == MSYJD(jd)) exit !重合节点
            enddo
            if(i > 3) exit
        enddo
        GrdNod(5:8) = MSYJD(jd)

        return
    endif


    !合并共线边为最长边
    NodDelSum = 0
    do 
        SidSum2 = 0; SidDel(:) = 0  !赋初值
        do i = 1,SidSum
            if(SidDel(i) == 1) cycle
            n1 = SidNod(1,i); n2 = SidNod(2,i)

            !查找共线边
            do i2 = i+1,SidSum
                do k = 1,2
                    na = SidNod(k,i2)
                    if((na == n1) .or. (na == n2)) exit
                enddo
                if(k > 2) cycle

                !判断节点B,C,D是否共线
                nb = SidNod(2,i2); if(k == 2) nb = SidNod(1,i2)
                nc = n1; if(na == n2) nc = n2
                nd = n2; if(na == n2) nd = n1

                vctr1(:) = ZB_JD(:,nb)-ZB_JD(:,nc); dS = .slqm. vctr1(:); vctr1(:) = vctr1(:)/dS    !单位化
                vctr2(:) = ZB_JD(:,nc)-ZB_JD(:,nd); dS = .slqm. vctr2(:); vctr2(:) = vctr2(:)/dS
                dS = .slqm. (vctr1(:)-vctr2(:)); if(dS < 2.E-2) exit
            enddo

            if(i2 <= SidSum) then   !将当前两条边合并
                SidDel(i2) = 1                 !标记为删除
                NodDelSum = NodDelSum+1
                NodDel(NodDelSum) = nc

                n1 = nb; n2 = nd            !更改端点
                if(n1 > n2) then             !交换
                    nn = n1; n1 = n2; n2 = nn
                endif

            else                                 !直接记录原边
            endif

            SidSum2 = SidSum2+1     !记录
            SidNod2(1,SidSum2) = n1; SidNod2(2,SidSum2) = n2
        enddo
        if(SidSum2 == SidSum) exit

        SidSum = SidSum2; SidNod(:,:) = SidNod2(:,:)
    enddo
    if(SidSum < 6) write(*,*) 'Something wrong with the agorithm to form the grid. 1111'

    !如果一条边的两个节点均已删除则删除
    SidDel(:) = 0
    do i = 1,SidSum
        do k = 1,2
            n1 = SidNod(k,i)
            do i2 = 1,NodDelSum
                if(n1 == NodDel(i2)) exit   !找到
            enddo
            if(i2 > NodDelSum) exit
        enddo
        if(k > 2) SidDel(i) = 1     !标记
    enddo
    do i = SidSum,1,-1
        if(SidDel(i) == 0) cycle
        do i2 = i+1,SidSum
            SidNod(:,i) = SidNod(:,i2)
        enddo
        SidSum = SidSum-1   !改变数目
    enddo


    !利用新边生成网格
    do k = 1,SidSum
        SidSum2 = SidSum; SidNod2(:,:) = SidNod(:,:)

        !计算底面1、2、3、4
        GrdNod(1:2) = SidNod(1:2,k)
        do i = 1,SidSum
            if(i == k) cycle

            n1 = SidNod(1,i); n2 = SidNod(2,i)  !两个节点
            if(n1 == GrdNod(2)) then    !n1重合
                GrdNod(3) = n2
                exit
            endif
            if(n2 == GrdNod(2)) then    !n2重合
                GrdNod(3) = n1
                exit
            endif
        enddo

        !如果是三角形则必须存在第三条边来连接1、3节点
        do i = 1,SidSum
            if(i == k) cycle

            n1 = SidNod(1,i); n2 = SidNod(2,i)  !两个节点
            if((n1 == GrdNod(1)) .and. (n2 == GrdNod(3))) exit
            if((n1 == GrdNod(3)) .and. (n2 == GrdNod(1))) exit
        enddo

        if(i <= SidSum) then          !如果是三角形
            GrdNod(4) = GrdNod(3)

        else                                     !如果是四边形
            SidNod2(1,i) = 0; SidNod2(1,k) = 0
            do
                do i2 = 1,SidSum
                    if(SidNod2(1,i2) == 0) cycle

                    n1 = SidNod(1,i2); n2 = SidNod(2,i2)  !两个节点
                    if(n1 == GrdNod(3)) then    !n1重合
                        GrdNod(4) = n2
                        SidNod2(1,i2) = 0
                        exit
                    endif
                    if(n2 == GrdNod(3)) then    !n2重合
                        GrdNod(4) = n1
                        SidNod2(1,i2) = 0
                        exit
                    endif
                enddo
                if(i2 > SidSum) exit

                !必须是一个闭合的面,即必须存在第四条边来连接1、4节点
                do i = 1,SidSum
                    n1 = SidNod(1,i); n2 = SidNod(2,i)  !两个节点
                    if((n1 == GrdNod(1)) .and. (n2 == GrdNod(4))) exit
                    if((n1 == GrdNod(4)) .and. (n2 == GrdNod(1))) exit
                enddo
                if(i <= SidSum) exit
            enddo

            if(i2 > SidSum) cycle        !初始边选取失败,需要改变初始边
        endif

        !计算顶面5、6、7、8
        !查找与其四个底面节点相连的点
        do i = 1,4
            do i2 = 1,SidSum
                n1 = SidNod(1,i2); n2 = SidNod(2,i2)  !两个节点
                if((n1 /= GrdNod(i)) .and. (n2 /= GrdNod(i))) cycle
                if(n2 == GrdNod(i)) n2 = n1
                if((n2 /= GrdNod(1)) .and. (n2 /= GrdNod(2)) .and. (n2 /= GrdNod(3)) .and. (n2 /= GrdNod(4))) exit  !找到
            enddo
            if(i2 > SidSum) exit

            GrdNod(4+i) = n2    !记录
        enddo

        if(i == 5) exit
    enddo
    end subroutine ReGrid3D2



    !删除单元上的悬点
    subroutine ReGrid3D(m,GrdNodSum,GrdNod)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m   !定义变量
    real*8 dS,vctr1(2:4),vctr2(2:4)
    integer i,j,k,kj,nf,i2,i3,jd,jd1,jd2,jAdd,n1,n2,nn,na,nb,nc,nd,iDel,iMax,nfMax
    integer GrdNodSum,GrdNod(100),NodDelSum,NodDel(100),SidSum,SidNod(2,100)       !GrdNod网格的节点,NodDel删除的节点,SidNod边连接节点


    !统计边
    SidSum = 0; SidNod(1,1) = 0; SidNod(2,1) = 0
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)     !循环面节点
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)
            if(n1 > n2) then      !交换
                nn = n1; n1 = n2; n2 = nn
            endif

            do i2 = 1,SidSum
                if((n1 == SidNod(1,i2)) .and. (n2 == SidNod(2,i2))) exit    !找到
            enddo
            if(i2 <= SidSum) cycle

            SidSum = SidSum+1   !记录边
            SidNod(1,SidSum) = n1; SidNod(2,SidSum) = n2
        enddo
    enddo

    !删除共线的边,并记录删除的节点NodDel
    iDel = 0; NodDelSum = 0; NodDel(1) = 0
    do i = SidSum,1,-1
        n1 = SidNod(1,i); n2 = SidNod(2,i)  !两个节点
        do i2 = 1,SidSum-iDel
            if(i2 == i) cycle
            do k = 1,2  !检查是否有连接
                na = SidNod(k,i2)
                if((na == n1) .or. (na == n2)) exit
            enddo
            if(k > 2) cycle

            !判断节点B,C,D是否共线
            if(k == 2) then
                nb = SidNod(1,i2)
            else
                nb = SidNod(2,i2)
            endif
            if(na == n2) then
                nc = n2
                nd = n1
            else
                nc = n1
                nd = n2
            endif

            vctr1(:) = ZB_JD(:,nb)-ZB_JD(:,nc); dS = .slqm. vctr1(:); vctr1(:) = vctr1(:)/dS    !单位化
            vctr2(:) = ZB_JD(:,nc)-ZB_JD(:,nd); dS = .slqm. vctr2(:); vctr2(:) = vctr2(:)/dS
            dS = .slqm. (vctr1(:)-vctr2(:)); if(dS > 1.E-2) cycle       !将当前点删除

            !删除节点C/nc
            NodDelSum = NodDelSum+1; NodDel(NodDelSum) = nc

            !删除当前边
            !将SideNod(:,i2)换为(nb,nd)，短边换长边
            if(nb>nd) then
                SidNod(1,i2) = nd
                SidNod(2,i2) = nb
            else
                SidNod(1,i2) = nb
                SidNod(2,i2) = nd
            endif

            !删除SideNod(:,i)这条边
            iDel = iDel+1
            do i3 = i,SidSum-iDel   !移动数组
                SidNod(1,i3) = SidNod(1,i3+1); SidNod(2,i3) = SidNod(2,i3+1)
            enddo
            exit
        enddo
    enddo

    !删除所有与NodDel相关的边
    do i = SidSum-iDel,1,-1
        n1 = SidNod(1,i); n2 = SidNod(2,i)  !两个节点
        do k = 1,NodDelSum
            if((NodDel(k) == n1) .or. (NodDel(k) == n2)) exit   !找到
        enddo
        if(k > NodDelSum) cycle

        iDel = iDel+1
        do i2 = i,SidSum-iDel   !移动元素
            SidNod(1,i2) = SidNod(1,i2+1); SidNod(2,i2) = SidNod(2,i2+1)
        enddo
    enddo
    do i = SidSum-iDel+1,SidSum
        SidNod(1,i) = 0; SidNod(2,i) = 0    !赋0
    enddo
    SidSum = SidSum-iDel


    !计算底面1、2、3、4
    !查找节点数目最多的面
    iMax =0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j); if(iMax > MSYJDXH(nf)-MSYJDXH(nf-1)) cycle
        nfMax = nf; iMax = MSYJDXH(nf)-MSYJDXH(nf-1)
    enddo

    !确定底面上的点(1\2\3\4)
    GrdNodSum = 0; GrdNod(1) = 0    !赋初值
    if(m == MLJWG(1,nfMax)) then
        jd1 = MSYJDXH(nfMax); jd2 = MSYJDXH(nfMax-1)+1; jAdd = -1
    else
        jd1 = MSYJDXH(nfMax-1)+1; jd2 = MSYJDXH(nfMax); jAdd = 1
    endif
    do jd = jd1,jd2,jAdd    !循环面节点
        do k = 1,NodDelSum
            if(NodDel(k) == MSYJD(jd)) exit
        enddo
        if(k <= NodDelSum) cycle

        GrdNodSum = GrdNodSum+1; GrdNod(GrdNodSum) = MSYJD(jd)  !记录
    enddo

    if(GrdNodSum < 3) write(*,*) 'Something wrong with the agorithm to form the grid. 1111'
    if(GrdNodSum > 4) write(*,*) 'Something wrong with the agorithm to form the grid. 2222'
    if(GrdNodSum == 3) GrdNod(4) = GrdNod(1)


    !计算顶面5、6、7、8
    !查找与其四个底面节点相连的点
    do i = 1,4
        do i2 = 1,SidSum
            n1 = SidNod(1,i2); n2 = SidNod(2,i2)    !两个节点
            if((n1 /= GrdNod(i)) .and. (n2 /= GrdNod(i))) cycle
            if(n2 == GrdNod(i)) n2 = n1
            if((n2 /= GrdNod(1)) .and. (n2 /= GrdNod(2)) .and. (n2 /= GrdNod(3)) .and. (n2 /= GrdNod(4))) exit  !找到
        enddo
        if(i2 > SidSum) write(*,*) 'Something wrong with the agorithm to form the grid. 3333'

        GrdNod(4+i) = n2    !记录
    enddo
    end subroutine ReGrid3D