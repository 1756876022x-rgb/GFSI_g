

!获取边界信息,注意:将物面边界放在前面,对称面边界放在最后
!获取边界信息. 定义-1至-99为物面边界,定义-101至-199为远场边界,定义-201至-299为对称面边界
subroutine BoundaryGridTreat()
    use MODULE_GRID
    implicit none
    integer i,j,k,m,jd,mb,ib,jb,nf,L1,WGZS_BJ20  !变量定义



    if(SSJBS == 0) write(*,*) '  Treat the boundary grid.........'

    !将原来申明的数组内存释放
    if(allocated(WGSX_BJ)) deallocate (WGSX_BJ)
    if(allocated(JDZS_BJ)) deallocate (JDZS_BJ)
    if(allocated(WGZS_BJ)) deallocate (WGZS_BJ)
    if(allocated(WGSYJDXH_BJ)) deallocate (WGSYJDXH_BJ)
    if(allocated(WGSYJD_BJ)) deallocate (WGSYJD_BJ)    !将原来申明的数组内存释放
    if(allocated(WGSYLJ_BJ)) deallocate (WGSYLJ_BJ)
    if(allocated(WG_BJDYWG)) deallocate (WG_BJDYWG)
    if(allocated(JD_BJDYJD)) deallocate (JD_BJDYJD)
    if(allocated(ZBJD_BJ)) deallocate (ZBJD_BJ)


    !计算边界及网格数目--------------------------
    WGZS_BJ2 = 0; WGSYJDXH_BJ2 = 0

    !物面
    k = 0; BJZS = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2    !标记
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -k) cycle
                WGZS_BJ2 = WGZS_BJ2+1   !网格数目
		        WGSYJDXH_BJ2 = WGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
	        enddo
	    enddo
	    if(WGZS_BJ20 == WGZS_BJ2) exit    !未找到网格则跳出
    enddo
    BJZS = BJZS-1; BJZS_WM = BJZS

    !远场
    k = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2    !标记
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -100-k) cycle
                WGZS_BJ2 = WGZS_BJ2+1   !网格数目
		        WGSYJDXH_BJ2 = WGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
        enddo
	    if(WGZS_BJ20 == WGZS_BJ2) exit    !未找到网格则跳出
    enddo
    BJZS = BJZS-1

    !对称面
    k = 0; BJZS_DCM1 = BJZS
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        WGZS_BJ20 = WGZS_BJ2    !标记
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -200-k) cycle
                WGZS_BJ2 = WGZS_BJ2+1   !网格数目
		        WGSYJDXH_BJ2 = WGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
	    enddo
	    if(WGZS_BJ20 == WGZS_BJ2) exit    !未找到网格则跳出
    enddo
    BJZS = BJZS-1; BJZS_DCM2 = BJZS


    !分配数组并初始化
    BJZS2 = BJZS
    allocate (WGSX_BJ(BJZS2),JDZS_BJ(0:BJZS2),WGZS_BJ(0:BJZS2))
    WGSX_BJ(:) = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0
    allocate (WGSYJDXH_BJ(0:WGZS_BJ2),WGSYJD_BJ(WGSYJDXH_BJ2),WGSYLJ_BJ(WGSYJDXH_BJ2))
    WGSYJDXH_BJ(:) = 0; WGSYJD_BJ(:) = 0; WGSYLJ_BJ(:) = 0    !初始化
    allocate (WG_BJDYWG(WGZS_BJ2))
    WG_BJDYWG(:) = 0

    if(WGZS2 < WGZS_BJ2) then
	    deallocate (NIN,JDLJWGXH,JDLJWG)    !释放数组
	    allocate (NIN(WGSYJDXH_BJ2),JDLJWGXH(0:WGSYJDXH_BJ2),JDLJWG(WGSYJDXH_BJ2))
    endif


    !处理边界信息
    BJZS = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0; WGSYJDXH_BJ(:) = 0
    !处理物面网格
    if(SSJBS == 0) write(*,*) '  Treat the wall.'
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1) !标记

        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -k) cycle !对应的邻居要匹配

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1
		        WG_BJDYWG(WGZS_BJ(BJZS)) = m
		        WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf) !记录节点
			        WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
			        WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
		        enddo
	        enddo
	    enddo

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit !未增加则跳出
        WGSX_BJ(BJZS) = -k
    enddo
    BJZS = BJZS-1


    !处理远场网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1) !标记

        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -100-k) cycle !对应的邻居要匹配

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf) !记录节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
        enddo

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit !未增加则跳出
        WGSX_BJ(BJZS) = -100-k
    enddo
    BJZS = BJZS-1


    !处理对称面网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > BJZS2) exit
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1) !标记

        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -200-k) cycle !对应的邻居要匹配

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf) !记录节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
	    enddo

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit !未增加则跳出
        WGSX_BJ(BJZS) = -200-k
    enddo
    BJZS = BJZS-1


    !对节点进行重新编号
    if(SSJBS == 0) write(*,*) '  Reorder the boundary grid.'
    JDZS_BJ(0) = 0; JDLJWGXH(:) = 0 !变量借用,用于记录对应关系
    do k = 1,BJZS
        JDZS_BJ(k) = JDZS_BJ(k-1); JDLJWG(:) = 0 !赋初值
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
	        do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	            ib = WGSYJD_BJ(jb); if(JDLJWG(ib) > 0) cycle

	            JDZS_BJ(k) = JDZS_BJ(k)+1
	            JDLJWGXH(JDZS_BJ(k)) = ib !变量借用
	            JDLJWG(ib) = JDZS_BJ(k)
	        enddo
        enddo

        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
	        do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb) !重新编号
	            ib = WGSYJD_BJ(jb)
	            WGSYJD_BJ(jb) = JDLJWG(ib)
	        enddo
        enddo
    enddo


    JDZS_BJ2 = JDZS_BJ(BJZS) !记录维数
    allocate (JD_BJDYJD(JDZS_BJ2),ZBJD_BJ(2:4,JDZS_BJ2))
    do i = 1,JDZS_BJ(BJZS)
        JD_BJDYJD(i) = JDLJWGXH(i)
        ZBJD_BJ(:,i) = ZB_JD(:,JD_BJDYJD(i)) !边界坐标
    enddo


    call FindNeibBD()  !查找邻居



    !输出边界网格
    open(5,file = './Output/Boundary.plt')
    do k = 1,BJZS
        write(5,*) 'variables = x,y,z'
        if((WGSX_BJ(k) < 0) .and. (WGSX_BJ(k) > -100)) then !输出物面边界
            write(5,*) 'zone t = "wall',k,'",n = ',JDZS_BJ(k)-JDZS_BJ(k-1),',e =  ',WGZS_BJ(k)-WGZS_BJ(k-1),',f = fepoint,et = quadrilateral'
        elseif((WGSX_BJ(k) < -100) .and. (WGSX_BJ(k) > -200)) then !输出远场边界
            write(5,*) 'zone t = "far',k,'",n = ',JDZS_BJ(k)-JDZS_BJ(k-1),',e =  ',WGZS_BJ(k)-WGZS_BJ(k-1),',f = fepoint,et = quadrilateral'
        elseif((WGSX_BJ(k) < -200) .and. (WGSX_BJ(k) > -300)) then !输出对称面边界
            write(5,*) 'zone t = "symmetry',k,'",n = ',JDZS_BJ(k)-JDZS_BJ(k-1),',e =  ',WGZS_BJ(k)-WGZS_BJ(k-1),',f = fepoint,et = quadrilateral'
        endif

        do ib = JDZS_BJ(k-1)+1, JDZS_BJ(k) !输出坐标
            write(5,*) ZB_JD(:,JD_BJDYJD(ib))
        enddo
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k) !输出网格拓扑
            do j = 1,WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1)
                GRDNOD(j) = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+j)-JDZS_BJ(k-1)
            enddo
            if(j == 5) write(5,*) GRDNOD(1:4)
            if(j == 4) write(5,*) GRDNOD(1),GRDNOD(1:3) !三角形
        enddo
    enddo
    close(5)
end subroutine BoundaryGridTreat



!查找边界网格的邻居
subroutine FindNeibBD()
    use MODULE_GRID
    implicit none
    integer i,j,j1,j2,k,k2,ib,mb,nb,n1,n2,mf,ks,jj,ni   !定义变量



    !统计每个节点连接的边界网格
    JDLJWG(:) = 0; JDLJWGXH(:) = 0
    do mb = 1,WGZS_BJ(BJZS)
	    do j = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	        JDLJWGXH(WGSYJD_BJ(j)) = JDLJWGXH(WGSYJD_BJ(j))+1   !连接数目加1
	    enddo
    enddo

    do i = 1,JDZS_BJ(BJZS)
	    JDLJWGXH(i) = JDLJWGXH(i)+JDLJWGXH(i-1)     !一维数组里面的分布
    enddo

    NIN(:) = 0
    do mb = 1,WGZS_BJ(BJZS)
	    do j = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	        NIN(WGSYJD_BJ(j)) = NIN(WGSYJD_BJ(j))+1 !中间变量，记录已保存的网格数目

	        JDLJWG(JDLJWGXH(WGSYJD_BJ(j)-1)+NIN(WGSYJD_BJ(j))) = mb
	    enddo
    enddo

    ks = 0; n2 = -1; WGSYLJ_BJ(:) = 0
    do k = 1,BJZS   !分边界计算
	    do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
	        do j = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
		        if(WGSYLJ_BJ(j) /= 0) cycle

		        n1 = WGSYJD_BJ(j)   !边的两个节点
		        n2 = j+1; if(n2 > WGSYJDXH_BJ(mb)) n2 = WGSYJDXH_BJ(mb-1)+n2-WGSYJDXH_BJ(mb)
		        n2 = WGSYJD_BJ(n2)

	            do ni = JDLJWGXH(n1-1)+1,JDLJWGXH(n1)
		            nb = JDLJWG(ni); if(mb == nb) cycle

		            do jj = WGSYJDXH_BJ(nb-1)+1,WGSYJDXH_BJ(nb) !循环边界网格的边
			            J1 = WGSYJD_BJ(jj)
			            J2 = jj+1; if(J2 > WGSYJDXH_BJ(nb)) J2 = WGSYJDXH_BJ(nb-1)+J2-WGSYJDXH_BJ(nb)
			            J2 = WGSYJD_BJ(J2)

			            if((J1 == n2) .and. (J2 == n1)) then    !已经找到,记录
			                WGSYLJ_BJ(j) = nb; WGSYLJ_BJ(jj) = mb
			                exit
			            endif
		            enddo

		            if(jj <= WGSYJDXH_BJ(nb)) exit   !已经找到,跳出
                enddo
                if(ni <= JDLJWGXH(n1)) cycle


                !查找边界交界处
                n1 = JD_BJDYJD(n1); n2 = JD_BJDYJD(n2)
                do k2 = 1,BJZS
                    mf = 1
                    do ib = JDZS_BJ(k2-1)+1,JDZS_BJ(k2)
                        if((JD_BJDYJD(ib) == n1) .or.(JD_BJDYJD(ib) == n2)) mf = mf+1
                        if(mf == 3) exit    !到达标记
                    enddo
                    if(mf /= 3) cycle

                    WGSYLJ_BJ(j) = -k2; exit
                enddo
                if( k2 <= BJZS) cycle   !不再往下执行

		        ks = ks+1
		        write(*,*) '  Grid number without neibs:',ZB_JD(3,JD_BJDYJD(n1)),ZB_JD(3,JD_BJDYJD(n2)) !输出提示
                pause
            enddo
        enddo
    enddo

    if(ks > 0) write(*,*) '  Grid number without neibs:',ks !输出提示
end subroutine FindNeibBD


!将边界网格面上的悬点删除
subroutine HanNodDel_bj(mb)
    use MODULE_GRID
    implicit none
    integer mb,j,jd_dq,jd_q,jd_h    !定义变量
    real*8 ds



    if(WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1) <= 4) then   !三角形和四边形
        MJDZS = WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1)
        MJD(1:MJDZS) = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1 : WGSYJDXH_BJ(mb))
        if(MJDZS == 3) MJD(4) = MJD(1)
        MJDZS = 4   !面节点总数
        return
    endif


    !如果面上有五个节点
    MJDZS = 0
    do j = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
        jd_dq = WGSYJD_BJ(j); jd_dq = JD_BJDYJD(jd_dq)
        jd_q = WGSYJD_BJ(WGSYJDXH_BJ(mb)); if(j > WGSYJDXH_BJ(mb-1)+1) jd_q = WGSYJD_BJ(j-1); jd_q = JD_BJDYJD(jd_q)   !前一个节点
        jd_h = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1); if(j < WGSYJDXH_BJ(mb)) jd_h = WGSYJD_BJ(j+1); jd_h = JD_BJDYJD(jd_h)   !后一个节点

        VECTOR1(:) = ZB_JD(:,jd_q)-ZB_JD(:,jd_dq); ds = .slqm. VECTOR1(:); VECTOR1(:) = VECTOR1(:)/ds
        VECTOR2(:) = ZB_JD(:,jd_dq)-ZB_JD(:,jd_h); ds = .slqm. VECTOR2(:); VECTOR2(:) = VECTOR2(:)/ds
        ds = .slqm. (VECTOR1(:)-VECTOR2(:)); if(ds < 1.E-2) cycle      !将当前点删除

        MJDZS = MJDZS+1; if(MJDZS > 4) exit
        MJD(MJDZS) = WGSYJD_BJ(j)
    enddo

    if(MJDZS == 2) then   !只是一条边
        MJDZS = 4; MJD(3) = MJD(2); MJD(4) = MJD(1)
    endif

    if(MJDZS == 3) then   !三角形
        MJDZS = 4; MJD(4) = MJD(1)
    endif
end subroutine HanNodDel_bj
