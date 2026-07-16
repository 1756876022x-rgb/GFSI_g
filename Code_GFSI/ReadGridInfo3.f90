

!读取网格
subroutine ReadGridInfo3()
    use MODULE_GFSI
    implicit none
    real*8 Pai    !定义变量
    integer i,j,m,nf,ib,mb
    
    !初算或续算
    if(.not. allocated(ZB_JD000)) then

	    !读取基本网格参数
        open(1,file = './Input/grid0.gm',form = 'unformatted') 
        read(1) KJWS,WGTSZS,JDZSZD,WGZSZD,MZSZD
        read(1) WGSYMXHZD,WGSYJDXHZD,MSYJDXHZD
        close(1)

        !分配空间
        allocate (JDZS(0:WGTSZS),WGZS(0:WGTSZS),MZS(0:WGTSZS)); JDZS(:) = 0; WGZS(:) = 0; MZS(:) = 0
        allocate (ZB_JD0(2:4,JDZSZD)); ZB_JD0(:,:) = 0.
        allocate (ZB_JD000(2:4,JDZSZD)) ; ZB_JD000(:,:) = 0.
        allocate (WGSYJDXH(0:WGZSZD),WGSYJD(WGSYJDXHZD)); WGSYJDXH(:) = 0; WGSYJD(:) = 0
        allocate (WGSYMXH(0:WGZSZD),WGSYM(WGSYMXHZD),SFKY_WG(WGZSZD),WGSYLJ(WGSYMXHZD))    !分配空间
        WGSYMXH(:) = 0; WGSYM(:) = 0; SFKY_WG(:) = 0; WGSYLJ(:) = 0
        allocate (MLJWG(2,MZSZD),MSYJDXH(0:MZSZD),MSYJD(MSYJDXHZD))
        MLJWG(:,:) = 0; MSYJDXH(:) = 0; MSYJD(:) = 0
        allocate (JDLJWGXH(0:JDZSZD),JDLJWG(WGSYJDXHZD))    !分配空间
        JDLJWGXH(:) = 0; JDLJWG(:) = 0


        !读取初始网格的信息
        JDZS(0) = 0; WGZS(0) = 0
        WGSYJDXH(0) = 0; WGSYMXH(0) = 0; MSYJDXH(0) = 0
        open(1,file = './Input/grid0.gm',form = 'unformatted')     !打开文件
        read(1) KJWS,WGTSZS,JDZSZD,WGZSZD,MZSZD
        read(1) WGSYMXHZD,WGSYJDXHZD,MSYJDXHZD

        read(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
        do i = 1,JDZS(WGTSZS)    !读取节点坐标
	        read(1) ZB_JD000(:,i)
        enddo
        do m = 1,WGZS(WGTSZS)    !读取网格状态
            read(1) SFKY_WG(m)
        enddo
        do m = 1,WGZS(WGTSZS)    !读取网格拓扑
	        read(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
        enddo
        do nf = 1,MZS(WGTSZS)    !读取网格面
	        read(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
        enddo
        do nf = 1,MZS(WGTSZS)    !读取面连接网格
	        read(1) MLJWG(:,nf)
        enddo
        do m = 1,WGZS(WGTSZS)    !读取节点
	        read(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
        enddo
        close(1)

    endif
    
    !初始网格存在ZB_JD000中，将其赋给ZB_JD0，随后ZB_JD0中的值会发生变化，不再代表初始网格坐标
    ZB_JD0 = ZB_JD000

    !计算邻居
    WGSYLJ(:) = 0
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)    !循环面
            nf = WGSYM(j)
            WGSYLJ(j) = MLJWG(1,nf)
            if(m == MLJWG(1,nf)) WGSYLJ(j) = MLJWG(2,nf)
        enddo    !循环面
    enddo

    call BoundaryGridTreat3()     !获取边界信息

end subroutine ReadGridInfo3
