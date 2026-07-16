

!查找体网格的邻居
subroutine FindNeib()
    use MODULE_GRID
    implicit none
    integer i,j,m,n,jj,jt,jt1,jt2,jtx,mf    !定义变量



    !计算节点连接的网格
    JDLJWGXH(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)
	        JDLJWGXH(WGSYJD(j)) = JDLJWGXH(WGSYJD(j))+1 !连接数目加1
	    enddo
    enddo

    do i = 1,JDZS(WGTSZS)
	    JDLJWGXH(i) = JDLJWGXH(i)+JDLJWGXH(i-1) !生成一维数组的分布
    enddo

    NIN(:) = 0; JDLJWG(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)  !记录连接的网格编号
	        i = WGSYJD(j)
	        NIN(i) = NIN(i)+1; JDLJWG(JDLJWGXH(i-1)+NIN(i)) = m
	    enddo
    enddo


    !开始查找
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	        if(WGSYLJ(j) /= 0) cycle

	        call FaceNode(m,j)  !获取面节点
	        MJD0(:) = MJD(:); MJDZS0 = MJDZS

            !查找所有与面j上的节点MJD0(1)相连接的网格
            do i = JDLJWGXH(MJD0(1)-1)+1,JDLJWGXH(MJD0(1))
		        n = JDLJWG(i); if(m == n) cycle

		        do jj = WGSYMXH(n-1)+1,WGSYMXH(n)
	                call FaceNode(n,jj)  !获取面节点
                    if(MJDZS0 /= MJDZS) cycle

                    do jt = 1,MJDZS
                        if(MJD(jt) == MJD0(1)) exit
                    enddo
                    if(jt > MJDZS) cycle    !没有重合点

                    mf = 1; jt2 = 1
                    do jtx = jt-1,jt-MJDZS+1,-1
                        jt1 = jtx; if(jt1 < 1) jt1 = jt1+MJDZS
                        jt2 = jt2+1
                        if(MJD(jt1) == MJD0(jt2)) mf = mf+1 !标记
                    enddo
		            if(mf < MJDZS) cycle

		            WGSYLJ(j) = n; WGSYLJ(jj) = m

		            exit    !已经找到邻居
		        enddo

                if(WGSYLJ(j) /= 0) exit
	        enddo
        enddo
    enddo
end subroutine FindNeib




!查找边界网格的邻居
subroutine FindNeib_BJ()
    use MODULE_GRID
    implicit none
    real*8 ds,zb,Clock1,Clock2  !定义变量
    real*8, allocatable :: disMin(:)
    integer i,j,k,m,ib,jb,mb,k1,k2,i0,m0,KJWS0,NUM


    allocate (disMin(JDZS_BJ2)) !分配数组

    write(*,*)'Find the neighbors of boundary grid.'
    write(*,*) ' It may take some mins.'
    NUM = 10000


    !计算节点连接的网格
    JDLJWGXH(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)
	        JDLJWGXH(WGSYJD(j)) = JDLJWGXH(WGSYJD(j))+1 !连接数目加1
	    enddo
    enddo

    do i = 1,JDZS(WGTSZS)
	    JDLJWGXH(i) = JDLJWGXH(i)+JDLJWGXH(i-1) !生成一维数组的分布
    enddo

    NIN(:) = 0; JDLJWG(:) = 0
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYJDXH(m-1)+1,WGSYJDXH(m)  !记录连接的网格编号
	        i = WGSYJD(j)
	        NIN(i) = NIN(i)+1; JDLJWG(JDLJWGXH(i-1)+NIN(i)) = m
	    enddo
    enddo


    !对每一边界进行循环
    do k = 1,BJZS
        write(*,"(2X,'Find the boundary:',I2)") k

        !记录没有邻居的节点
        NIN(:) = -100   !公共变量
        do m = 1,WGZS(WGTSZS)
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= 0) cycle

	            call FaceNode(m,j)  !获取面节点
	            NIN(MJD(1:MJDZS)) = 100
            enddo
        enddo


        !计算边界节点距无邻居节点的最短距离
        call CPU_Time(Clock1)
        disMin(:) = 1000000.
        do ib = JDZS_BJ(k-1)+1,JDZS_BJ(k)
            if(mod(ib,NUM) == 0) then   !输出提示
                call CPU_Time(Clock2)
                write(*,100) (ib-JDZS_BJ(k-1))*100/(JDZS_BJ(k)-JDZS_BJ(k-1)),(JDZS_BJ(k)-ib)*1./(ib-JDZS_BJ(k-1))*(Clock2-Clock1)/60.
            endif


            i0 = 0      !标记
            do i = 1,JDZS(WGTSZS)
                if(NIN(i) < 0) cycle
                ds = .slqm. (ZB_JD(:,i)-ZBJD_BJ(:,ib)); if(disMin(ib) < ds) cycle

                i0 = i; disMin(ib) = ds
                if(ds < SFCHPJ) exit    !已经找到
            enddo
            if(i0 == 0) cycle    !有对称面时会出现

            JD_BJDYJD(ib) = i0; NIN(i0) = -100
        enddo


        do ib = JDZS_BJ(k-1)+1,JDZS_BJ(k)
            if(disMin(ib) > SFCHPJ2) then
                write(*,"(4X,'disMin(ib) > SFCHPJ2, Boundary:',I2,', node:',I5,', disMin:',E11.4)") k,ib,disMin(ib)   !输出提示
                pause
            endif
        enddo


        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            MJDZS0 = 0  !计算节点数
	        do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
                MJDZS0 = MJDZS0+1
                MJD0(MJDZS0) = JD_BJDYJD(WGSYJD_BJ(jb))
            enddo

            !查找所有与边界上的节点MJD0(1)相连接的网格
	        do m0 = JDLJWGXH(MJD0(1)-1)+1,JDLJWGXH(MJD0(1))
		        m = JDLJWG(m0)

		        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
		            if(WGSYLJ(j) /= 0) cycle
	                call FaceNode(m,j)      !获取面节点
                    if(MJDZS0 /= MJDZS) cycle

                    do k1 = 1,MJDZS0
                        do k2 = 1,MJDZS0
                            if(MJD(k2) /= MJD0(k1)) cycle
                            MJDZS = MJDZS-1; exit   !计算重合点次数
                         enddo
                    enddo
                    if(MJDZS /= 0) cycle

		            WGSYLJ(j) = WGSX_BJ(k); exit    !找到邻居
		        enddo

                if(j <= WGSYMXH(m)) exit
            enddo

            if(m0 > JDLJWGXH(MJD0(1))) then
                write(*,"(4X,'Something wrong with the boundary:',I2,', grid:',I5)") k,mb   !输出提示
                pause
            endif
        enddo


        !如果生成了附面层网格,且存在对称面,则标记对称面节点,将附面层网格归为第一个对称面
        if((WGSX_BJ(k) /= -201) .or. (SCWGFF < 10) .or. (SCWGFF > 19)) cycle
        !查找对称面的轴及坐标
        VECTOR1(:) = -1.E+10; VECTOR2(:) = 1.E+10
        do ib = JDZS_BJ(k-1)+1,JDZS_BJ(k)
            do i = 2,4
                VECTOR1(i) = dmax1(VECTOR1(i), ZBJD_BJ(i,ib))   !找出最大值
                VECTOR2(i) = dmin1(VECTOR2(i), ZBJD_BJ(i,ib))   !找出最小值
            enddo
        enddo
        zb = 1.E+10     !对称面的位置
        do i = 2,4
            if(zb < dabs(VECTOR1(i)-VECTOR2(i))) cycle
            zb = dabs(VECTOR1(i)-VECTOR2(i)); KJWS0 = i  !对称面所在的轴
        enddo
        zb = (VECTOR1(KJWS0)+VECTOR2(KJWS0))/2.

        !标记对称面
        do m = 1,WGZS(WGTSZS)
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= 0) cycle

	            call FaceNode(m,j)  !获取面节点

                do i = 1,MJDZS
                    if(dabs(ZB_JD(KJWS0,MJD(i))-zb) > SFCHPJ2) exit
                enddo

                if(i > MJDZS) WGSYLJ(j) = WGSX_BJ(k)   !找到邻居
            enddo
        enddo
    enddo



    !如果没有输入边界,则认为边界有三种类型:对称面(y=0,可以没有)、物面(ds<-BJZS)和远场
    if(BJZS < 0) then
    !标记对称面(y=0,可以没有)
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            if(WGSYLJ(j) /= 0) cycle

	        call FaceNode(m,j)  !获取面节点

            do i = 1,MJDZS
                if(dabs(ZB_JD(3,MJD(i))) > 1.E-6) exit
            enddo

            if(i > MJDZS) WGSYLJ(j) = -201   !标记边界属性
        enddo
    enddo

    !标记物面(ds<-BJZS)
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            if(WGSYLJ(j) /= 0) cycle

            i = WGSYJD(WGSYJDXH(m))
            if((.slqm. ZB_JD(:,i)) < -BJZS) WGSYLJ(j) = -1   !标记边界属性
        enddo
    enddo


    !标记远场(其它)
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            if(WGSYLJ(j) == 0) WGSYLJ(j) = -101   !标记边界属性
        enddo
    enddo
    endif


    !释放内存
    deallocate (disMin)

100 format(4X,'Finished:',I3,'%;   Remained(Mins):',F7.2)
end subroutine FindNeib_BJ
