

!处理边界单元,以便与流场计算一致,此处重叠两层
subroutine BoundaryCellTreat()
    use MODULE_GRID
    implicit none
    integer i,j,m,m2,n,nf,jd,kkk !定义变量


    do kkk = 1,3
        !标记边界点:网格属性SFKY_WG(m) = 1与非1网格的交接面
        NIN(:) = 0
        do m = 1,WGZS(WGTSZS)
            if(SFKY_WG(m) /= 1) cycle
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)    !循环所有面
	            nf = WGSYLJ(j); if(nf < 0) cycle; if(SFKY_WG(nf) == 1) cycle

                nf = WGSYM(j)
	            NIN(MSYJD(MSYJDXH(nf-1)+1 : MSYJDXH(nf))) = 1 !面节点标记为1
            enddo
        enddo
        !标记边界网格:边界点连接的网格且SFKY_WG(m) /= 1
        do i = 1,JDZS(WGTSZS)
            if(NIN(i) == 0) cycle
	        do j = JDLJWGXH(i-1)+1,JDLJWGXH(i) !节点连接网格
	            m = JDLJWG(j); if(SFKY_WG(m) /= 1) cycle
	            SFKY_WG(m) = -1  !网格设为不可用
	        enddo
        enddo
    enddo


    !剔除在物体内部的网格
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) == 1) cycle

	    if(SFKY_M(m) == -1) SFKY_WG(m) = 1
    enddo

    !把已经得到的贡献单元赋给边界网格
    do m = 1,WGZS(WGTSZS)
        if(SFKY_WG(m) /= -1) cycle

	    if(SFKY_M(m) > 0) SFKY_WG(m) = SFKY_M(m)+1
    enddo

end subroutine BoundaryCellTreat
