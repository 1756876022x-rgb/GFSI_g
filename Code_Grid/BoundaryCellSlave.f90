

!查找洞边界的贡献单元
subroutine BoundaryCellSlave()
    use MODULE_GRID
    implicit none
    integer k0,k1,k2,j,m,m2,n,jd,kkk,kkk2  !变量定义


    write(*,*) '   Begin to find the slave....'


    allocate (ZXJLDYWG(WGZS2)); ZXJLDYWG(:) = 0.  !分配空间

    !查找第k1套网格在第k2套网格中的贡献单元
    do k1 = 1,WGTSZS    !循环每套网格
        write(*,*) '   Treat the grid:',k1

        do k0 = k1-WGTSZS+1,k1-1    !查找贡献单元
		    k2 = k0; if(k2 <= 0) k2 = k2+WGTSZS
!		    if((k1 > 1) .and. (k0 /= 1)) cycle     !将后面网格的贡献单元限制在第一套


            !计算最小距离对应的物面网格编号
            call FindZXJLWM(k1,k2)

            !$OMP PARALLEL DO PRIVATE(n,m2,kkk,kkk2) NUM_THREADS(JCZS)
            do m = WGZS(k1-1)+1,WGZS(k1)
                if(SFKY_WG(m) /= -1) cycle


                !检查邻居是否已经找到贡献单元
                do j = WGSYMXH(m-1)+1,WGSYMXH(m)
                    n = WGSYLJ(j); if(n < 0) cycle
                    if(SFKY_WG(n) > 1) exit
                enddo

                if(j <= WGSYMXH(m)) then !如果邻居已经找到贡献单元
                    m2 = SFKY_WG(n)-1
                else !如果邻居没有贡献单元
                    m2 = ZXJLDYWG(m)
                endif

                kkk2 = 10   !赋值
                do kkk = 1,kkk2
                    call FindSlave(m,m2)   !查找网格m的贡献单元m2

                    if(m2 == -100001) exit
                    if(m2 < 0) then   !如果不成功,重新赋初值
                        m2 = WGZS(k2-1)+1+kkk*(WGZS(k2)-WGZS(k2-1))/kkk2
                        m2 = min(m2,WGZS(k2))
!                        write(*,*)'Slave not found, change initial m2:',m2-WGZS(k2-1)
                        cycle
                    endif

                    if(SFKY_WG(m2) == 0) SFKY_WG(m) = m2+1 !记录贡献单元
                    exit
                enddo
                if(kkk > kkk2) then !输出信息
                    write(*,*) '    The slave of M is not found.m=',m
                    pause
                endif
            enddo
            !$OMP END PARALLEL DO
        enddo
    enddo


    deallocate (ZXJLDYWG)
end subroutine BoundaryCellSlave


!穷举法
!计算第kts1套网格的边界网格到第kts2套网格的物面的最小距离对应的网格编号ZXJLDYWG
subroutine FindZXJLWM(kts1,kts2)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: kts1,kts2
    real*8 s2,ss,dsMin
    real*8 vctr1(2:4),vctr2(2:4)
    real*8, allocatable:: ZBGX_WM(:,:)
    integer j,k,m,jd,jb,mb,n1,n2


    !初始化
    allocate (ZBGX_WM(2:4,WGZS_BJ2)); ZBGX_WM(:,:) = 0.


    !$OMP PARALLEL PRIVATE(j,k,m,jd,jb,mb,n1,n2,s2,ss,dsMin,vctr1,vctr2) NUM_THREADS(JCZS)

    !计算第kts2套网格的物面网格的格心坐标
    !$OMP DO
    do mb = WGZS_BJ(BJZS_QT(kts2-1))+1,WGZS_BJ(BJZS_QT(kts2))
        s2 = 0.; vctr1(:) = 0.
	    do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	        n1 = WGSYJD_BJ(jb); n1 = JD_BJDYJD(n1)
	        n2 = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1); if(jb < WGSYJDXH_BJ(mb)) n2 = WGSYJD_BJ(jb+1); n2 = JD_BJDYJD(n2)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            vctr1(:) = vctr1(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        ZBGX_WM(:,mb) = vctr1(:)/s2
    enddo
    !$OMP ENDDO


    !$OMP DO
    do m = WGZS(kts1-1)+1,WGZS(kts1)
        if(SFKY_WG(m) /= -1) cycle


        !计算网格格心vctr2
        call CalCellCenter(m,vctr2(:))

        !计算到物面网格格心的最短距离
        dsMin = 1.E+10; n1 = 0
        do mb = WGZS_BJ(BJZS_QT(kts2-1))+1,WGZS_BJ(BJZS_QT(kts2))
            ss = .slqm. (vctr2(:)-ZBGX_WM(:,mb))
            if(dsMin < ss) cycle
            dsMin = ss; n1 = mb
        enddo

        ZXJLDYWG(m) = WG_BJDYWG(n1)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    deallocate (ZBGX_WM)
end subroutine FindZXJLWM
