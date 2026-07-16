

!对所有的网格属性进行标记
subroutine GridPropertyMark()
    use MODULE_GRID
    implicit none
    integer i,j,m,jb,mb,nf,k0,k1,k2,m2,n1,n2,kkk,kkk2     !定义变量
    real*8, allocatable:: ZBGX_WM(:,:)
    real*8 ds1,ds2,s2,ss,vctr(2:4)


    !初始化
    allocate (ZBGX_WM(2:4,WGZS_BJ(BJZS_WM))); ZBGX_WM(:,:) = 0.

    !计算第kts2套网格的物面网格的格心坐标
    !$OMP PARALLEL DO PRIVATE(n1,n2,s2,ss,vctr) NUM_THREADS(JCZS)
    do mb = 1,WGZS_BJ(BJZS_WM)
        s2 = 0.; vctr(:) = 0.
	    do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)     !循环边界网格的所有节点
	        n1 = WGSYJD_BJ(jb); n1 = JD_BJDYJD(n1)
	        n2 = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1); if(jb < WGSYJDXH_BJ(mb)) n2 = WGSYJD_BJ(jb+1); n2 = JD_BJDYJD(n2)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            vctr(:) = vctr(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        ZBGX_WM(:,mb) = vctr(:)/s2     !得到网格的格心坐标
    enddo
    !$OMP END PARALLEL DO


    !开始计算节点属性
    do k1 = 1,WGTSZS
        write(*,*) '   Treat the grid:',k1

	    !标记节点是否可用
        !$OMP PARALLEL DO PRIVATE(m2,mb,k0,k2,kkk,kkk2,ss,ds1,ds2,vctr) NUM_THREADS(JCZS)
	    do m = WGZS(k1-1)+1,WGZS(k1)
		    if(SFKY_WG(m) == -100001) cycle

            !网格m的格心坐标vctr
            call CalCellCenter(m,vctr(:))


		    !计算网格m的格心到k1物面的最短距离ds1
            ds1 = 1.E+10
            do mb = WGZS_BJ(BJZS_QT(k1-1))+1,WGZS_BJ(BJZS_QT(k1))
                ds1 = dmin1(ds1, .slqm. (vctr(:)-ZBGX_WM(:,mb)))
            enddo

		    !计算网格m的格心到k2物面的最短距离ds2,并记录对应的物面边界处的网格m2
            ds2 = 1.E+10; m2 = 0
            do k2 = WGTSZS,1,-1
		        if(k2 == k1) cycle
                do mb = WGZS_BJ(BJZS_QT(k2-1))+1,WGZS_BJ(BJZS_QT(k2))     !循环所有边界网格
                    ss = .slqm. (vctr(:)-ZBGX_WM(:,mb)); if(ds2 < ss) cycle
                    ds2 = ss; m2 = WG_BJDYWG(mb); k0 = k2      !记录
                enddo
            enddo

		    if(ds1 < ds2) cycle


            kkk2 = 10; k2 = k0     !赋值
            do kkk = 1,kkk2
			    !从网格m2出发查找节点i的贡献单元.
                call FindSlave2(vctr(:),m2)   !查找某点的贡献单元m2
                if(m2 /= -100) exit

                !如果查找失败
                m2 = WGZS(k2-1)+1+kkk*(WGZS(k2)-WGZS(k2-1))/kkk2
                m2 = min(m2,WGZS(k2))
!                write(*,*)'Slave not found, change initial m2:',m2-WGZS(k2-1)
                cycle
            enddo
            if(kkk > kkk2) then
                write(*,*) '    The slave of M is not found.m=',m
                pause
            endif

		    if(m2 > 0) then	        !如果找到了贡献单元m2
                if(SFKY_WG(m2) == -100001) cycle
			    SFKY_WG(m) = 1; if(SFKY_WG(m2) == 0) SFKY_M(m) = m2

		    elseif(m2 == -1) then !如果找到了物面边界
			    SFKY_WG(m) = 1; SFKY_M(m) = -1    !物体内部的网格是严禁作为边界的

		    elseif(m2 == -2) then !如果找到了远场边界或内部边界
            endif
	    enddo
	    !$OMP END PARALLEL DO
    enddo

    do m = 1,WGZS(WGTSZS)
	    if(SFKY_WG(m) == -100001) SFKY_WG(m) = 1     !标记
    enddo


    !处理边界单元,以便与流场计算一致,此处重叠一层
    do kkk = 1,4
        !标记边界点:网格属性SFKY_WG(m) = 1与非1网格的交接面
        NIN(:) = 0
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 1) cycle
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)     !循环所有面
	            m2 = WGSYLJ(j); if(m2 < 0) cycle; if(SFKY_WG(m2) == 1) cycle

                nf = WGSYM(j)
	            NIN(MSYJD(MSYJDXH(nf-1)+1 : MSYJDXH(nf))) = 1     !标记
            enddo
        enddo
        !标记边界网格:边界点连接的网格且SFKY_WG(m) /= 1
        do i = 1,JDZS(WGTSZS)
            if(NIN(i) == 0) cycle
	        do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)     !循环所有节点连接网格
	            m = JDLJWG(j); if(SFKY_WG(m) /= 1) cycle
	            SFKY_WG(m) = -1          !为插值层
	            if((kkk == 1)) SFKY_WG(m) = -100    !为重叠层 .and. (m > WGZS(1))
	        enddo
        enddo
    enddo


    !剔除在物体内部的网格
    !$OMP PARALLEL DO PRIVATE(m2,ss,ds2,vctr) NUM_THREADS(JCZS)
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) == 1) cycle

        if(SFKY_M(m) > 1) cycle
	    if(SFKY_M(m) == -1) then
	        SFKY_WG(m) = 1     !剔除
	        cycle
        endif

        if(SFKY_WG(m) >= 0) cycle

        call CalCellCenter(m,vctr(:))    !网格m的格心坐标vctr
	    !计算网格m的格心到所有物面的最短距离对应的物面边界处的网格m2
        ds2 = 1.E+10; m2 = 0
        do mb = 1,WGZS_BJ(BJZS_WM)
            ss = .slqm. (vctr(:)-ZBGX_WM(:,mb)); if(ds2 < ss) cycle
            ds2 = ss; m2 = WG_BJDYWG(mb)     !记录
        enddo

        call FindSlave2(vctr(:),m2)   !查找某点的贡献单元m2
        if(m2 /= -1) cycle
        SFKY_WG(m) = 1 !如果找到了物面边界
        SFKY_M(m) = m2
    enddo
    !$OMP END PARALLEL DO

    !处理重叠层:如果其邻居存在不可用
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) /= -100) cycle
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)     !循环网格所有的面
            if(WGSYLJ(j) < 0) cycle
            if(SFKY_WG(WGSYLJ(j)) == 1) exit
        enddo
        if(j <= WGSYMXH(m)) then
            SFKY_WG(m) = -1     !重新赋值
        else
            SFKY_WG(m) = 0     !重新赋值
        endif
    enddo

    !把已经得到的贡献单元赋给边界网格
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) /= -1) cycle

	    if(SFKY_M(m) > 0) SFKY_WG(m) = SFKY_M(m)+1
    enddo

    !如果网格m的贡献单元m2不可用,且m2的邻居可用,则将m2标记为可用
    kkk = 1
    do while(kkk > 0)
        kkk = 0
        do m = 1,WGZS(WGTSZS)     !循环所有的网格
            m2 = SFKY_WG(m)-1; if(m2 <= 0) cycle; if(SFKY_WG(m2) == 0) cycle
            do j = WGSYMXH(m2-1)+1,WGSYMXH(m2)     !循环网格所有的面
                if(WGSYLJ(j) < 0) cycle
                if(SFKY_WG(WGSYLJ(j)) == 0) exit
            enddo
            if(j > WGSYMXH(m2)) cycle
            SFKY_WG(m2) = 0     !重新赋值
            kkk = 1
        enddo
    enddo

    !消除孤点
    !如果只有一个网格不可用
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) == 0) cycle
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)     !循环网格所有的面
            if(WGSYLJ(j) < 0) cycle
            if(SFKY_WG(WGSYLJ(j)) /= 0) exit
        enddo
        if(j > WGSYMXH(m)) SFKY_WG(m) = 0    !重新赋值
    enddo

    !检查:每个可用的网格的所有邻居都必须要有贡献单元
    do m = 1,WGZS(WGTSZS)
         if(SFKY_WG(m) /= 0) cycle
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)    !循环网格所有的面
            if(WGSYLJ(j) < 0) cycle
            if(SFKY_WG(WGSYLJ(j)) == 1) exit
        enddo
        if(j > WGSYMXH(m)) cycle
        SFKY_WG(m) = -1
	    if(SFKY_M(m) > 0) SFKY_WG(m) = SFKY_M(m)+1   !记录
    enddo

    !检查网格的贡献单元是否属于不可用
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) <= 1) cycle
        if(SFKY_WG(SFKY_WG(m)-1) /= 0) SFKY_WG(m) = -1  !重新查找贡献单元
    enddo


    deallocate (ZBGX_WM)
end subroutine GridPropertyMark
