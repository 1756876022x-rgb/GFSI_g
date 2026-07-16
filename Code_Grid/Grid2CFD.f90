    !将网格输出给CFD程序
    subroutine Grid2CFD()
    use MODULE_CFD
    use MODULE_GRID, only: &
    KJWS_ => KJWS, &
    WGTSZS_ => WGTSZS, &
    JDZS_ => JDZS, &
    WGZS_ => WGZS, &
    MZS_ => MZS, &
    WGSYMXH_ => WGSYMXH, &
    WGSYJDXH_ => WGSYJDXH, &
    MSYJDXH_ => MSYJDXH, &
    ZB_JD_ => ZB_JD, &
    SFKY_WG_ => SFKY_WG, &
    WGSYM_ => WGSYM, &
    MSYJD_ => MSYJD, &
    MLJWG_ => MLJWG, &
    WGSYJD_ => WGSYJD
    implicit none
    
    KJWS = KJWS_
    WGTSZS = WGTSZS_
    JDZSZD = JDZS_(WGTSZS_)
    WGZSZD = WGZS_(WGTSZS_)
    MZSZD = MZS_(WGTSZS_)
    WGSYMXHZD = WGSYMXH_(WGZS_(WGTSZS_))
    WGSYJDXHZD = WGSYJDXH_(WGZS_(WGTSZS_))
    MSYJDXHZD = MSYJDXH_(MZS_(WGTSZS_))

    !进行网格数组的初始化
    allocate (JDZS(0:WGTSZS),WGZS(0:WGTSZS),MZS(0:WGTSZS))
    JDZS(:) = 0; WGZS(:) = 0; MZS(:) = 0
    allocate (SFKY_WG(WGZSZD),SFKY_M(MZSZD))
    SFKY_WG(:) = 0; SFKY_M(:) = 0
    allocate (WGSYMXH(0:WGZSZD),WGSYM(WGSYMXHZD),WGSYLJ(WGSYMXHZD)) !分配空间
    WGSYMXH(:) = 0; WGSYM(:) = 0; WGSYLJ(:) = 0
    allocate (WGSYJDXH(0:WGZSZD),WGSYJD(WGSYJDXHZD))
    WGSYJDXH(:) = 0; WGSYJD(:) = 0
    allocate (MLJWG(2,MZSZD),MSYJDXH(0:MZSZD),MSYJD(MSYJDXHZD)) !分配空间
    MLJWG(:,:) = 0; MSYJDXH(:) = 0; MSYJD(:) = 0
    allocate (JDLJWGXH(0:JDZSZD),JDLJWG(WGSYJDXHZD))
    JDLJWGXH(:) = 0; JDLJWG(:) = 0
    allocate (ZB_JD(2:4,JDZSZD),ZB_GX(2:4,WGZSZD)) !分配空间
    ZB_JD(:,:) = 0.; ZB_GX(:,:) = 0.
    allocate (FXSL_MX(2:4,MZSZD),WGTJ(WGZSZD),DWMZXJL(WGZSZD))
    FXSL_MX(:,:) = 0.; WGTJ(:) = 0.; DWMZXJL(:) = 0.
    allocate (ZB_MX(2:4,MZSZD)); ZB_MX(:,:) = 0. !分配空间并初始化

    JDZS(0) = 0; WGZS(0) = 0
    WGSYJDXH(0) = 0; WGSYMXH(0) = 0; MSYJDXH(0) = 0

    JDZS(:) = JDZS_(:)
    WGZS(:) = WGZS_(:)
    MZS(:) = MZS_(:)
    
    ZB_JD(:,:) = ZB_JD_(:,:)
    SFKY_WG(:) = SFKY_WG_(:)
    WGSYMXH(:) = WGSYMXH_(:)
    WGSYM(:) = WGSYM_(:)
    MSYJDXH(:) = MSYJDXH_(:)
    MSYJD(:) = MSYJD_(:)
    MLJWG(:,:) = MLJWG_(:,:)
    WGSYJDXH(:) = WGSYJDXH_(:)
    WGSYJD(:) = WGSYJD_(:)
    end subroutine Grid2CFD

    
    
    
    
    
    
    
    
    !subroutine SaveGrid()
    !use MODULE_GRID
    !implicit none
    !integer i,j,k,m,nf  !变量定义
    !integer JDZSMT,WGZSMT,MZSMT,WGSYMXHMT,WGSYJDXHMT,MSYJDXHMT
    !integer JDZSZD,WGZSZD,MZSZD,WGSYMXHZD,WGSYJDXHZD,MSYJDXHZD
    !
    !write(*,*)
    !write(*,*) '  ****************************************'
    !write(*,*) '  **** GRID Saved,SSJBS =',  SSJBS,  '****'
    !write(*,*) '  ****************************************'
    !write(*,*)
    !
    !open(1,file = './Input/XuSuan/grid.gm',form = 'unformatted')     !输出网格文件
    !write(1) KJWS,WGTSZS,JDZS(WGTSZS),WGZS(WGTSZS),MZS(WGTSZS)
    !write(1) WGSYMXH(WGZS(WGTSZS)),WGSYJDXH(WGZS(WGTSZS)),MSYJDXH(MZS(WGTSZS))
    !    
    !write(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
    !do i = 1,JDZS(WGTSZS)   !输出坐标
    !    write(1) ZB_JD(:,i)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !输出网格状态
    !    write(1) SFKY_WG(m)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !输出网格拓扑
    !    write(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
    !enddo
    !do nf = 1,MZS(WGTSZS)   !输出面节点
    !    write(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
    !enddo
    !do nf = 1,MZS(WGTSZS)   !输出面连接的网格
    !    write(1) MLJWG(:,nf)
    !enddo
    !do m = 1,WGZS(WGTSZS)   !输出网格节点
    !    write(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
    !enddo
    !close(1)
    !end