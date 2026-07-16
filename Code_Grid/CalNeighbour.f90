    !CalNeighbour
    subroutine CalNeighbour()
    use MODULE_GRID
    implicit none
    integer i,j,m,nf    !定义变量

    !计算邻居
    WGSYLJ(:) = 0
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            WGSYLJ(j) = MLJWG(1,nf)
            if(m == MLJWG(1,nf)) WGSYLJ(j) = MLJWG(2,nf)    !本能是本身
        enddo
    enddo
    end subroutine CalNeighbour

    
    
    
    
    
    
    
    !
    !
    !!读入网格
    !subroutine ReadGrid()
    !use MODULE_GRID
    !implicit none
    !integer i,j,m,nf    !定义变量
    !
    !
    !!计算网格维数
    !KJWS = 0; JDZS2 = 0; WGZS2 = 0; MZS2 = 0
    !WGSYJDXH2 = 0; WGSYMXH2 = 0; WGSYJDXH2 = 0
    !if(SSJBS <= 1) open(1,file = './CalInfo_Grid/grid0.gm',form = 'unformatted')    !打开文件
    !if(SSJBS > 1) open(1,file = './CalInfo_Grid/grid.gm',form = 'unformatted') 
    !read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !close(1)
    !
    !
    !allocate (JDZS(0:WGTSZS),WGZS(0:WGTSZS),MZS(0:WGTSZS))  !分配内存
    !JDZS(:) = 0; WGZS(:) = 0; MZS(:) = 0
    !allocate (WGSYJDXH(0:WGZS2),WGSYJD(WGSYJDXH2))
    !WGSYJDXH(:) = 0; WGSYJD(:) = 0
    !allocate (WGSYMXH(0:WGZS2),WGSYM(WGSYMXH2),SFKY_WG(WGZS2),WGSYLJ(WGSYMXH2))  !分配内存
    !WGSYMXH(:) = 0; WGSYM(:) = 0; SFKY_WG(:) = 0; WGSYLJ(:) = 0
    !allocate (SFKY_M(MZS2),MLJWG(2,MZS2))
    !MLJWG(:,:) = 0; SFKY_M(:) = 0
    !allocate (MSYJDXH(0:MZS2),MSYJD(MSYJDXH2))  !分配内存
    !MSYJDXH(:) = 0; MSYJD(:) = 0
    !allocate (JDSX(0:JDZS2),NIN(JDZS2),JDLJWGXH(0:JDZS2),JDLJWG(WGSYJDXH2))
    !JDSX(:) = 0; NIN(:) = 0; JDLJWGXH(:) = 0; JDLJWG(:) = 0
    !allocate (ZB_JD(2:4,JDZS2))  !分配内存
    !ZB_JD(:,:) = 0.
    !
    !
    !
    !!开始读取网格参数
    !JDZS(0) = 0; WGZS(0) = 0
    !WGSYJDXH(0) = 0; WGSYMXH(0) = 0; MSYJDXH(0) = 0
    !if(SSJBS <= 1) open(1,file = './CalInfo_Grid/grid0.gm',form = 'unformatted')    !打开文件
    !if(SSJBS > 1) open(1,file = './CalInfo_Grid/grid.gm',form = 'unformatted') 
    !read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !
    !read(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
    !do i = 1,JDZS(WGTSZS)   !读取坐标
    !    read(1) ZB_JD(:,i)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !读取网格状态
    !    read(1) SFKY_WG(m)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !读取网格拓扑
    !    read(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
    !enddo
    !do nf = 1,MZS(WGTSZS)   !读取面节点
    !    read(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
    !enddo
    !do nf = 1,MZS(WGTSZS)   !读取面连接网格
    !    read(1) MLJWG(:,nf)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !读取网格节点
    !    read(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
    !enddo
    !close(1)
    !
    !
    !!计算邻居
    !WGSYLJ(:) = 0
    !do m = 1,WGZS(WGTSZS)
    !    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
    !        nf = WGSYM(j)
    !        WGSYLJ(j) = MLJWG(1,nf)
    !        if(m == MLJWG(1,nf)) WGSYLJ(j) = MLJWG(2,nf)    !本能是本身
    !    enddo
    !enddo
    !end subroutine ReadGrid
    !







    
    
    
    
    
    
    !
    !!计算网格维数
    !KJWS = 0; JDZS2 = 0; WGZS2 = 0; MZS2 = 0
    !WGSYJDXH2 = 0; WGSYMXH2 = 0; WGSYJDXH2 = 0
    !
    !if(SSJBS <= 1) then
    !    open(1,file = './Input/grid0.gm',form = 'unformatted')    !打开文件
    !    read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !    read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !    close(1)
    !
    !    allocate (JDZS(0:WGTSZS),WGZS(0:WGTSZS),MZS(0:WGTSZS))  !分配内存
    !    JDZS(:) = 0; WGZS(:) = 0; MZS(:) = 0
    !    allocate (WGSYJDXH(0:WGZS2),WGSYJD(WGSYJDXH2))
    !    WGSYJDXH(:) = 0; WGSYJD(:) = 0
    !    allocate (WGSYMXH(0:WGZS2),WGSYM(WGSYMXH2),SFKY_WG(WGZS2),WGSYLJ(WGSYMXH2))  !分配内存
    !    WGSYMXH(:) = 0; WGSYM(:) = 0; SFKY_WG(:) = 0; WGSYLJ(:) = 0
    !    allocate (SFKY_M(MZS2),MLJWG(2,MZS2))
    !    MLJWG(:,:) = 0; SFKY_M(:) = 0
    !    allocate (MSYJDXH(0:MZS2),MSYJD(MSYJDXH2))  !分配内存
    !    MSYJDXH(:) = 0; MSYJD(:) = 0
    !    allocate (JDSX(0:JDZS2),NIN(JDZS2),JDLJWGXH(0:JDZS2),JDLJWG(WGSYJDXH2))
    !    JDSX(:) = 0; NIN(:) = 0; JDLJWGXH(:) = 0; JDLJWG(:) = 0
    !    allocate (ZB_JD(2:4,JDZS2))  !分配内存
    !    ZB_JD(:,:) = 0.
    !    allocate (ZB_JD0(2:4,JDZS2))  !分配内存
    !    ZB_JD0(:,:) = 0.
    !
    !    !开始读取网格参数
    !    JDZS(0) = 0; WGZS(0) = 0
    !    WGSYJDXH(0) = 0; WGSYMXH(0) = 0; MSYJDXH(0) = 0
    !    open(1,file = './Input/grid0.gm',form = 'unformatted')    !打开文件
    !    read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !    read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !
    !    read(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
    !    do i = 1,JDZS(WGTSZS)   !读取坐标
    !        read(1) ZB_JD(:,i)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格状态
    !        read(1) SFKY_WG(m)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格拓扑
    !        read(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
    !    enddo
    !    do nf = 1,MZS(WGTSZS)   !读取面节点
    !        read(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
    !    enddo
    !    do nf = 1,MZS(WGTSZS)   !读取面连接网格
    !        read(1) MLJWG(:,nf)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格节点
    !        read(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
    !    enddo
    !    close(1)
    !
    !    ZB_JD0 = ZB_JD
    !
    !elseif(SSJBS == SSJBS0 + 1) then
    !
    !    open(1,file = './Input/grid0.gm',form = 'unformatted')    !打开文件
    !    read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !    read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !    close(1)
    !
    !    allocate (JDZS(0:WGTSZS),WGZS(0:WGTSZS),MZS(0:WGTSZS))  !分配内存
    !    JDZS(:) = 0; WGZS(:) = 0; MZS(:) = 0
    !    allocate (WGSYJDXH(0:WGZS2),WGSYJD(WGSYJDXH2))
    !    WGSYJDXH(:) = 0; WGSYJD(:) = 0
    !    allocate (WGSYMXH(0:WGZS2),WGSYM(WGSYMXH2),SFKY_WG(WGZS2),WGSYLJ(WGSYMXH2))  !分配内存
    !    WGSYMXH(:) = 0; WGSYM(:) = 0; SFKY_WG(:) = 0; WGSYLJ(:) = 0
    !    allocate (SFKY_M(MZS2),MLJWG(2,MZS2))
    !    MLJWG(:,:) = 0; SFKY_M(:) = 0
    !    allocate (MSYJDXH(0:MZS2),MSYJD(MSYJDXH2))  !分配内存
    !    MSYJDXH(:) = 0; MSYJD(:) = 0
    !    allocate (JDSX(0:JDZS2),NIN(JDZS2),JDLJWGXH(0:JDZS2),JDLJWG(WGSYJDXH2))
    !    JDSX(:) = 0; NIN(:) = 0; JDLJWGXH(:) = 0; JDLJWG(:) = 0
    !    allocate (ZB_JD(2:4,JDZS2))  !分配内存
    !    ZB_JD(:,:) = 0.
    !    allocate (ZB_JD0(2:4,JDZS2))  !分配内存
    !    ZB_JD0(:,:) = 0.
    !
    !    !开始读取网格参数
    !    JDZS(0) = 0; WGZS(0) = 0
    !    WGSYJDXH(0) = 0; WGSYMXH(0) = 0; MSYJDXH(0) = 0
    !    open(1,file = './Input/grid0.gm',form = 'unformatted')    !打开文件
    !    open(2,file = './Input/XuSuan/grid.gm',form = 'unformatted')    !打开文件
    !    read(1) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !    read(1) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !    read(2) KJWS,WGTSZS,JDZS2,WGZS2,MZS2
    !    read(2) WGSYMXH2,WGSYJDXH2,MSYJDXH2
    !
    !    read(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
    !    read(2) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
    !    do i = 1,JDZS(WGTSZS)   !读取坐标
    !        read(1) ZB_JD0(:,i)
    !        read(2) ZB_JD(:,i)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格状态
    !        read(1) SFKY_WG(m)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格拓扑
    !        read(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
    !    enddo
    !    do nf = 1,MZS(WGTSZS)   !读取面节点
    !        read(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
    !    enddo
    !    do nf = 1,MZS(WGTSZS)   !读取面连接网格
    !        read(1) MLJWG(:,nf)
    !    enddo
    !    do m = 1,WGZS(WGTSZS)   !读取网格节点
    !        read(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
    !    enddo
    !
    !    close(1)
    !    close(2)
    !else
    !    !
    !endif
    !
    
    