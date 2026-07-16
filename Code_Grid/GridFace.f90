

!计算网格面子程序
!将二维网格和三维四面体、金字塔、三棱柱和六面体转换到面格式
subroutine GridFace()
    use MODULE_GRID
    implicit none
    integer i,j,k,m,n,jk,jn,jt,jt1,jt2,jtx,mf,nf,MZS1   !定义变量



    !初始化
    if(allocated(MZS)) deallocate(MZS)  !释放内存
    if(allocated(SFKY_M)) deallocate(SFKY_M)
    if(allocated(MLJWG)) deallocate(MLJWG)
    if(allocated(MSYJDXH)) deallocate(MSYJDXH)
    if(allocated(MSYJD)) deallocate(MSYJD)


    !计算面参数,并进行初始化
    MZS2 = 0; MSYJDXH2 = 0
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            n = WGSYLJ(j); if(n > m) cycle

            MZS2 = MZS2+1               !面总数
            MSYJDXH2 = MSYJDXH2+4       !作了假设,需要改进
        enddo
    enddo

    allocate (MZS(0:WGTSZS),SFKY_M(MZS2),MLJWG(2,MZS2)) !分配内存
    MZS(:) = 0; MLJWG(:,:) = 0; SFKY_M(:) = 0
    allocate (MSYJDXH(0:MZS2),MSYJD(MSYJDXH2))
    MSYJDXH(:) = 0; MSYJD(:) = 0


    !统计面上的网格信息
    MZS1 = 0; MSYJDXH(0) = 0    !赋初值
    do k = 1,WGTSZS
        do m = WGZS(k-1)+1,WGZS(k)
            do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                n = WGSYLJ(j); if(n > m) cycle

                call FaceNode(m,j)   !获取当前网格面的节点

                MZS1 = MZS1+1
                MLJWG(1,MZS1) = m; WGSYM(j) = MZS1
                MSYJDXH(MZS1) = MSYJDXH(MZS1-1)
                do i = 1,MJDZS
                    MSYJDXH(MZS1) = MSYJDXH(MZS1)+1 !面节点序号
                    MSYJD(MSYJDXH(MZS1)) = MJD(i)
                enddo


                if(n == 0) then
                    write(*,*) j-WGSYMXH(m-1),'th neib is 0 of grid:',m     !输出提示
                    pause

                elseif(n < 0) then
                    MLJWG(2,MZS1) = n

                else
		            MJD0(:) = MJD(:); MJDZS0 = MJDZS    !赋初值

		            do jn = WGSYMXH(n-1)+1,WGSYMXH(n)
		                if(WGSYLJ(jn) /= m) cycle    !两个网格可能共用超过一个面的情况

		                call FaceNode(n,jn)     !获取面节点
		                if(MJDZS0 /= MJDZS) cycle

                        do jt = 1,MJDZS
                            if(MJD(jt) == MJD0(1)) exit !两个节点重合
                        enddo
                        if(jt > MJDZS) cycle

                        mf = 1; jt2 = 1     !标记
                        do jtx = jt-1,jt-MJDZS+1,-1
                            jt1 = jtx; if(jt1 < 1) jt1 = jt1+MJDZS
                            jt2 = jt2+1
                            if(MJD(jt1) == MJD0(jt2)) mf = mf+1
                        enddo

		                if(mf == MJDZS) exit    !正确
                    enddo
                    if(jn > WGSYMXH(n))  then
                        write(*,*) '    error 11111'
                        write(*,*) '    ms neibs:',(WGSYLJ(jk),jk = WGSYMXH(m-1)+1,WGSYMXH(m))  !输出提示
                        write(*,*) '    ns neibs:',(WGSYLJ(jk),jk = WGSYMXH(n-1)+1,WGSYMXH(n))
                        pause
                    endif

                    MLJWG(2,MZS1) = n   !记录面连接网格
                    WGSYM(jn) = MZS1
                endif
            enddo
        enddo

        MZS(k) = MZS1   !面总数
    enddo


    !检查邻居
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = MLJWG(1,nf)
            if(m == MLJWG(1,nf)) n = MLJWG(2,nf)

            if(n /= WGSYLJ(j)) then     !输出提示
                write(*,*) 'Something wrong with the grid face.'
            endif
        enddo
    enddo

 
    WGSYLJ(:) = 0   !网格所有邻居
    do m = 1,WGZS(WGTSZS)
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            WGSYLJ(j) = MLJWG(1,nf)
            if(m == MLJWG(1,nf)) WGSYLJ(j) = MLJWG(2,nf)    !不能是本身
        enddo
    enddo

end subroutine GridFace
