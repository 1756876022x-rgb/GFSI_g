
!删除重合的节点
subroutine DeletDuplicateNode()
    use MODULE_GRID

    implicit none
    real*8 ds,Clock0,Clock1,Clock2  !定义变量
    real*8, allocatable :: disMin(:) !disMin两个节点间的最短距离,JZJDBH记住节点编号(用于记录最短距离节点的编号和节点重新编号后的编号)
    integer i,i2,j,k,m,k2,kkk,nn,WGSX_TI_KN,NUM,mf
    integer, allocatable :: ndl(:),JZJDBH(:)



    !初始化
    allocate (disMin(JDZS2),ndl(0:WGTSZS),JZJDBH(JDZS2))


    WGSX_TI_KN = 100000

    !计算节点连接的网格JDLJWG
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


    !记录没有邻居的节点NIN(i) = 100
    NIN(:) = -100
    do m = 1,WGZS(WGTSZS)
	    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            if(WGSYLJ(j) /= 0) cycle

	        call FaceNode(m,j)  !找到面节点
	      
	        NIN(MJD(1:MJDZS)) = 100 !标记
        enddo
    enddo


    ndl(:) = 0  !赋初值
    do k = 1,WGTSZS
        ndl(k) = ndl(k-1)
        do i = JDZS(k-1)+1,JDZS(k)
            if(NIN(i) > 0) ndl(k) = ndl(k)+1    !统计数目
        enddo
        write(*,*) 'Grids no neibs is:',k,ndl(k)-ndl(k-1)
    enddo
  

    write(*,*) 'Delete the duplicate node.'
    write(*,*) ' Mark the deleted node. It may take some Mins.'
    call CPU_Time(Clock0)
    NUM = 5000


    !先处理体网格
    JZJDBH(:) = 0
    do kkk = 1,WGSX_TI_KN
        do
            mf = 0  !用于标记的变量
            do k = WGTSZS,1,-1
                if(WGSX_TI(k) /= kkk) cycle
                write(*,"(2X,'Treat the body grid:',I2)") k


                !删除第k套网格中重合的节点
                !计算距节点i最近的节点JZJDBH(i)及其距离disMin
                call CPU_Time(Clock1)
                nn = 0; JZJDBH(:) = 0; disMin(:) = 1.e+10
                do i = JDZS(k),JDZS(k-1)+1,-1
                    if((NIN(i) < 0) .or. (JZJDBH(i) == -1)) cycle

                    nn = nn+1   !输出显示的控制参数
                    if(mod(nn,NUM) == 0) then
                        call CPU_Time(Clock2)   !获取时间
                        write(*,100) nn*100/(ndl(k)-ndl(k-1)),(ndl(k)-ndl(k-1)-nn)*1./nn*(Clock2-Clock1)/60.
                    endif


                    do k2 = 1,k
                        if(WGSX_TI(k2) /= kkk) cycle  !网格k与k2应具有相同的属性

                        do i2 = JDZS(k2-1)+1,JDZS(k2)
                            if((i2 == i) .or. (NIN(i2) < 0)) cycle

                            ds = .slqm. (ZB_JD(:,i2)-ZB_JD(:,i)); if(disMin(i) < ds) cycle
                            disMin(i) = ds; JZJDBH(i) = i2; if(ds >= SFCHPJ) cycle
                            NIN(i) = -1; JZJDBH(i2) = -1; exit     !JZJDBH(i2)标记为-1则表示已经被i依赖,不允许删除
                        enddo
                        if(i2 <= JDZS(k2)) exit
                    enddo
                enddo


                !节点间的最短距离满足删除条件(disMin<SFCHPJ2),则标记节点
                do i = JDZS(k),JDZS(k-1)+1,-1
                    if((disMin(i) > SFCHPJ2) .or. (JZJDBH(i) == -1)) cycle
                    NIN(i) = -1; JZJDBH(JZJDBH(i)) = -1
                enddo

                !删除标记过的节点i,并通知与之相连的网格改变节点编号
                do j = WGSYJDXH(WGZS(k-1))+1,WGSYJDXH(WGZS(WGTSZS))
                    i = WGSYJD(j); if(NIN(i) == -1) WGSYJD(j) = JZJDBH(i)     !NIN标记为-99则表示已经从网格中删除
                enddo

                !修改属性
                do i = JDZS(k-1)+1,JDZS(k)
                    if(NIN(i) /= -1) cycle

                    mf = 1; NIN(i) = -99     !NIN标记为-99则表示已经从网格中删除
                enddo
            enddo

            if(mf == 0) exit    !跳出判据
            write(*,*) 'Do it again...'
        enddo
    enddo

    call CPU_Time(Clock2)
    write(*,"(2X,'Finished, this process spended (Mins):',F7.4)") (Clock2-Clock0)/60.   !输出时间



    !节点重新编号
    write(*,*) 'Reorder the node.'
    write(*,*) ' Record the move steps of each node. It may take some Mins.'
    do i = 1,JDZS(WGTSZS)   !记录初始位置
        JZJDBH(i) = i
    enddo
    ndl(:) = 0  !赋初值
    do k = 1,WGTSZS
        ndl(k) = ndl(k-1)
        do i = JDZS(k-1)+1,JDZS(k)
            if(NIN(i) == -99) ndl(k) = ndl(k)+1  !计算删除的数目
        enddo
    enddo
    write(*,*) 'Total deleted node is',ndl(WGTSZS)
    call CPU_Time(Clock0)   !获取当前时间
    do k = 1,WGTSZS
        nn = 0
        call CPU_Time(Clock1)   !获取当前时间
        do i = JDZS(k-1)+1,JDZS(k)
            if(NIN(i) /= -99) cycle

            nn = nn+1
            if(mod(nn,NUM) == 0) then
                call CPU_Time(Clock2)   !获取当前时间
                write(*,100) nn*100/(ndl(k)-ndl(k-1)),(ndl(k)-ndl(k-1)-nn)*1./nn*(Clock2-Clock1)/60.
            endif

            JZJDBH(i+1:JDZS(WGTSZS)) = JZJDBH(i+1:JDZS(WGTSZS))-1   !之后的位置均向前移动
        enddo
    enddo
    do i = 1,JDZS(WGTSZS)
	    ZB_JD(:,JZJDBH(i)) = ZB_JD(:,i)  !重新记录坐标
    enddo
    do j = 1,WGSYJDXH(WGZS(WGTSZS))
        WGSYJD(j) = JZJDBH(WGSYJD(j))  !重新记录节点
    enddo

    JDZS(:) = JDZS(:)-ndl(:)


    !需要完善,有多个体网格但只将其中部分合并
    JDZS(1) = JDZS(WGTSZS)
    WGZS(1) = WGZS(WGTSZS)
    WGTSZS = 1

    !计算体网格套数
!    do k = 1,WGTSZS
!         do k2 = k+1,WGTSZS
!             if(WGSX_TI(k2) /= WGSX_TI(k)) cycle
!            WGTSZS = WGTSZS-1
!           exit
!         enddo
!     enddo


    call CPU_Time(Clock2)   !获取当前时间
    write(*,"(2X,'Finished, this process spended (Mins):',F7.2)") (Clock2-Clock0)/60.


    write(*,*)'Find the neighbors of body grid after node deleted.'
    call FindNeib()  !查找体邻居



    !释放内存
    deallocate (disMin,ndl,JZJDBH)

100 format(4X,'Finished:',I3,'%;   Remained(Mins):',F7.2)
end subroutine DeletDuplicateNode
