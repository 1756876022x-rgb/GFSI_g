

!获取边界信息. 定义-1至-99为物面边界,定义-101至-199为远场边界,定义-201至-299为对称面边界
subroutine BoundaryGridTreat3()
    use MODULE_GFSI
    implicit none
    integer i,j,k,m,jd,mb,ib,jb,nf,nn,L1    !定义变量
    integer iBJZS2,iWGZS_BJ2,iWGSYJDXH_BJ2,iWGZS_BJ20
    integer GrdNodSum,GrdNod(100)



!    write(*,*) '  Treat the boundary grid.........'


    iWGZS_BJ2 = 0; iWGSYJDXH_BJ2 = 0    !赋初值

    !物面
    k = 0; BJZS = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        iWGZS_BJ20 = iWGZS_BJ2
        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -k) cycle
                iWGZS_BJ2 = iWGZS_BJ2+1    !边界网格数目+1
		        iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
	        enddo
	    enddo
	    if(iWGZS_BJ20 == iWGZS_BJ2) exit    !查找完毕
    enddo
    BJZS = BJZS-1; BJZS_WM = BJZS

    !远场
    k = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        iWGZS_BJ20 = iWGZS_BJ2
        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -100-k) cycle
                iWGZS_BJ2 = iWGZS_BJ2+1    !边界网格数目+1
		        iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
        enddo
	    if(iWGZS_BJ20 == iWGZS_BJ2) exit    !查找完毕
    enddo
    BJZS = BJZS-1

    !对称面
    k = 0
    do while(k < 100)
        k = k+1; BJZS = BJZS+1
        iWGZS_BJ20 = iWGZS_BJ2
        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                if(WGSYLJ(j) /= -200-k) cycle
                iWGZS_BJ2 = iWGZS_BJ2+1    !边界网格数目+1
		        iWGSYJDXH_BJ2 = iWGSYJDXH_BJ2+MSYJDXH(WGSYM(j))-MSYJDXH(WGSYM(j)-1)
            enddo
	    enddo
	    if(iWGZS_BJ20 == iWGZS_BJ2) exit    !查找完毕
    enddo
    BJZS = BJZS-1



    !初始化
    iBJZS2 = BJZS
    allocate (WGSX_BJ(iBJZS2),JDZS_BJ(0:iBJZS2),WGZS_BJ(0:iBJZS2))
    WGSX_BJ(:) = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0
    allocate (WGSYJDXH_BJ(0:iWGZS_BJ2),WGSYJD_BJ(iWGSYJDXH_BJ2))    !分配空间
    WGSYJDXH_BJ(:) = 0; WGSYJD_BJ(:) = 0
    allocate (WG_BJDYWG(iWGZS_BJ2)); WG_BJDYWG(:) = 0
    allocate (NIN(iWGSYJDXH_BJ2)); NIN(:) = 0

    if(WGZSZD < iWGZS_BJ2) then    !对于特殊情况
	    deallocate (JDLJWGXH,JDLJWG)
	    allocate (JDLJWGXH(0:iWGSYJDXH_BJ2),JDLJWG(iWGSYJDXH_BJ2))
	    JDLJWGXH(:) = 0; JDLJWG(:) = 0
    endif


    BJZS = 0; JDZS_BJ(:) = 0; WGZS_BJ(:) = 0; WGSYJDXH_BJ(:) = 0    !赋初值
    !处理物面网格
    if(SSJBS < 0) write(*,*) '  Treat the wall.'
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > iBJZS2) exit    !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)    !循环所有网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1    !网格数目+1
		        WG_BJDYWG(WGZS_BJ(BJZS)) = m
		        WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)    !循环节点
			        WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
			        WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
		        enddo
	        enddo
	    enddo    !循环所有网格

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        WGSX_BJ(BJZS) = -k
    enddo
    BJZS = BJZS-1


    !处理远场网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > iBJZS2) exit    !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)    !循环所有的网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -100-k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1    !网格数目+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)    !循环节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
        enddo    !循环所有的网格

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        WGSX_BJ(BJZS) = -100-k
    enddo
    BJZS = BJZS-1


    !处理对称面网格
    k = 0
    do while(k < 100)
        k = k+1
        BJZS = BJZS+1; if(BJZS > iBJZS2) exit    !设置终止条件
        WGZS_BJ(BJZS) = WGZS_BJ(BJZS-1)

        do m = 1,WGZS(WGTSZS)    !循环所有的网格
            if(SFKY_WG(m) /= 0) cycle
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                nf = WGSYM(j)
                if(WGSYLJ(j) /= -200-k) cycle

                WGZS_BJ(BJZS) = WGZS_BJ(BJZS)+1    !网格数目+1
                WG_BJDYWG(WGZS_BJ(BJZS)) = m
                WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS)-1)

		        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)    !循环节点
                    WGSYJDXH_BJ(WGZS_BJ(BJZS)) = WGSYJDXH_BJ(WGZS_BJ(BJZS))+1
                    WGSYJD_BJ(WGSYJDXH_BJ(WGZS_BJ(BJZS))) = MSYJD(jd)
                enddo
            enddo
	    enddo    !循环所有的网格

	    if(WGZS_BJ(BJZS) == WGZS_BJ(BJZS-1)) exit
        WGSX_BJ(BJZS) = -200-k
    enddo
    BJZS = BJZS-1


    !对节点进行重新编号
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
    allocate (JD_BJDYJD(JDZS_BJZS)); JD_BJDYJD(:) = 0    !分配空间
    do i = 1,JDZS_BJ(BJZS)
        JD_BJDYJD(i) = JDLJWGXH(i)
    enddo

    WGZS_BJZS = WGZS_BJ(BJZS)    !重新赋值
    WGSYJDXH_BJZS = WGSYJDXH_BJ(WGZS_BJ(BJZS))



    !释放内存
    deallocate (WGSX_BJ,NIN)
end subroutine BoundaryGridTreat3
