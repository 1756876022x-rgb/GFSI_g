
!内部边界插值,需要插值出格心的值
subroutine InnerBoundaryTreat()
    use MODULE_CFD
    implicit none
    integer i,j,k,m,n,m2,i2,mf,neibSum,neib(500)    !定义变量
    real*8 vctr(2:4),Qgx(5),Qf(5),TMuF,VcF,KWf(2),weit,weitSum

    mf = 1     !是1/否0包括共节点的所有网格

    !$OMP PARALLEL DO PRIVATE(i,j,k,m,n,m2,i2,mf,neibSum,neib,   &
    !$OMP                                           vctr,Qgx,Qf,TMuF,VcF,KWf,weit,weitSum) NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        m2 = SFKY_WG(m)-1; if(m2 <= 0) cycle

        !记录贡献单元m2及其所有邻居
        neibSum = 1; neib(neibSum) = m2
        do j = WGSYMXH(m2-1)+1,WGSYMXH(m2)
            n = WGSYLJ(j)

	        if(n < 0) then  !边界网格
	            neibSum = neibSum+1; neib(neibSum) = -j
	        else
	            if(SFKY_WG(n) /= 1) then
	                neibSum = neibSum+1; neib(neibSum) = n
	            endif
	        endif
        enddo

        if(mf == 1) then     !记录所有与网格m2共用节点的网格
            do j = WGSYJDXH(m2-1)+1,WGSYJDXH(m2)
	            do i = JDLJWGXH(WGSYJD(j)-1)+1,JDLJWGXH(WGSYJD(j))
	                n = JDLJWG(i); if(n == m2) cycle; if(SFKY_WG(n) == 1)  cycle

                    do k = 1,neibSum    !检查是否已经记录
                        if(n == neib(k)) exit
                    enddo
                    if(k <= neibSum) cycle

	                neibSum = neibSum+1; neib(neibSum) = n  !记录
                enddo
	        enddo
        endif

        Qf(:) = 0; TMuF = 0; VcF = 0; KWf(:) = 0; weitSum = 0   !赋初值
        do k = 1,neibSum
            n = neib(k)
            if(n < 0) then
                j = -n; n = WGSYLJ(j)
            endif

            !计算邻居网格格心坐标gxzb(此处用vctr代替)和流场参数Qgx
	        if(n > 0) then
	            if(SFKY_WG(n) /= 0) cycle
	            vctr(:) = ZB_GX(:,n); Qgx(:) = YSBL(:,n)
	        else
	            call GhostCell(WGSYM(j),vctr,Qgx)        !计算虚网格格心坐标gxzb和流场参数Qgx
	        endif

            weit = 1./(.slqm. (ZB_GX(:,m)-vctr(:))); weitSum = weitSum+weit
            Qf(:) = Qf(:)+Qgx(:)*weit   !求和
            if(n > 0) then
                if(NXJSLX >= 20) TMuF = TMuF+TLNX(n)*weit
                if((NXJSLX >= 20) .and. (NXJSLX < 30)) VcF = VcF+VC(n)*weit
                if(NXJSLX >= 30) KWf(:) = KWf(:)+KWT(:,n)*weit
            endif
        enddo

        YSBL(:,m) = Qf(:)/weitSum   !加权平均
        if(NXJSLX >= 20) then     !湍流计算
            TLNX(m) = TMuF/weitSum
            if(NXJSLX < 30) VC(m) = VcF/weitSum
            if(NXJSLX >= 30) KWT(:,m) = KWf(:)/weitSum
        endif
    enddo
    !$OMP END PARALLEL DO
end subroutine InnerBoundaryTreat
