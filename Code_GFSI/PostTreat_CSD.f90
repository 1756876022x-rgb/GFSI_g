    subroutine PostTreat_CSD
    use Module_GFSI
    implicit none
    integer i,m,nf       !定义变量
    
    if(savedata == 1) then
        write(*,*)
        write(*,*) '  *************** Saving Grid data ...   SSJBS =',  SSJBS,  '***************'
        write(*,*)

        open(1,file = './Input/XuSuan/grid.gm',form = 'unformatted')   !输出网格文件
        write(1) KJWS,WGTSZS,JDZS(WGTSZS),WGZS(WGTSZS),MZS(WGTSZS)
        write(1) WGSYMXH(WGZS(WGTSZS)),WGSYJDXH(WGZS(WGTSZS)),MSYJDXH(MZS(WGTSZS))

        write(1) (JDZS(i),WGZS(i),MZS(i), i = 1,WGTSZS)
        do i = 1,JDZS(WGTSZS)   !输出坐标
            write(1) ZB_JD0(:,i)
        enddo
        do m = 1,WGZS(WGTSZS)   !输出网格状态
            write(1) SFKY_WG(m)
        enddo
        do m = 1,WGZS(WGTSZS)   !输出网格拓扑
            write(1) WGSYMXH(m), (WGSYM(i), i = WGSYMXH(m-1)+1,WGSYMXH(m))
        enddo
        do nf = 1,MZS(WGTSZS)   !输出面节点
            write(1) MSYJDXH(nf), (MSYJD(i), i = MSYJDXH(nf-1)+1,MSYJDXH(nf))
        enddo
        do nf = 1,MZS(WGTSZS)   !输出面连接网格
            write(1) MLJWG(:,nf)
        enddo
        do m = 1,WGZS(WGTSZS)   !输出网格节点
            write(1) WGSYJDXH(m), (WGSYJD(i), i = WGSYJDXH(m-1)+1,WGSYJDXH(m))
        enddo
        close(1)
    endif
    end