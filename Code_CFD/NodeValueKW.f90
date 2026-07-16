

!基于距离的节点重构方法
subroutine RECONSTRNODPARA_KW()
    use MODULE_CFD
    implicit none
    real*8 weit,weitSum,Tm,CMu  !定义变量
    integer i,j,k,m,jd,nf


    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(m,weit,weitSum)
    do i = 1,JDZS(WGTSZS)
        weitSum = 0.; KWT_JD(:,i) = 0.  !赋初值
	    do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
	        m = JDLJWG(j); if(SFKY_WG(m) == 1) cycle

            weit = 1./(.slqm. (ZB_GX(:,m)-ZB_JD(:,i)))
	        weitSum = weitSum+weit
	        KWT_JD(:,i) = KWT_JD(:,i)+KWT(:,m)*weit !求和
	    enddo

	    if(weitSum > 1.E-20) then
	        KWT_JD(:,i) = KWT_JD(:,i)/weitSum   !加权平均
	    else
	        KWT_JD(:,i) = KWFLOW(:)*(1.E-5)
        endif
    enddo
    !$OMP END DO


    !物面边界
    !$OMP DO PRIVATE(nf,Tm,CMu)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); if((MLJWG(2,nf) < -100) .or. (MLJWG(2,nf) > 0)) cycle

            Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
            CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)    !层流粘性系数
            Tm = 60.*CMu/(YSBL(1,m)*BETA1_KW*(DWMZXJL(m)*LNS)**2)

            !处理所有节点
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                KWT_JD(1,MSYJD(jd)) = 0.
                KWT_JD(2,MSYJD(jd)) = Tm
            enddo
	    enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
end subroutine RECONSTRNODPARA_KW
