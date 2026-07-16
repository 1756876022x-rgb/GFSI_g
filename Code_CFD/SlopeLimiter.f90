

!限制器，调用返回的是XZQ
subroutine SlopeLimiter()
    use MODULE_CFD
    implicit none
    real*8 phai,e2,eps,ds,ds2,delt,delt1,delt2  !定义变量
    real*8 gxzb(2:4),Qgx(5),vctr1(2:4)
    real*8 QMax(5),QMin(5),dQf(5)
    integer j,m,n,nf,kj

    !$OMP PARALLEL DO PRIVATE(phai,e2,eps,ds,ds2,delt,delt1,delt2,   &
    !$OMP                             Qgx,gxzb,vctr1,QMax,QMin,dQf,n,nf) NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        eps = 1.e-10    !赋初值
        XZQ(:,m) = 10

        !先找出邻居中流场参数的最大值QMax和最小值QMin
        QMax(:) = YSBL(:,m); QMin(:) = YSBL(:,m)

	    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	        n = WGSYLJ(j)
	        if(n > 0) then
                if(SFKY_WG(n) /= 1)  then
	                do kj = 1,5
	                    QMax(kj) = dmax1(QMax(kj),YSBL(kj,n))   !最大值
	                    QMin(kj) = dmin1(QMin(kj),YSBL(kj,n))   !最小值
	                enddo
	            endif
	        endif
	    enddo

        e2 = dabs(WGTJ(m))
        e2 = XZQCS_VENK*XZQCS_VENK*XZQCS_VENK*e2

	    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	        nf = WGSYM(j); n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) == 1)  cycle

            !计算矢径与梯度的乘积dQf
            delt = dble(2)
            if(YFPZCG > 2) then
                do kj = 1,5
                    dQf(kj) = QTIDU(:,kj,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m)) !矢量点积
                enddo

                if(n > 0) then
                    if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                        ds = .slqm. (ZB_MX(:,nf)-ZB_GX(:,m))    !距离
                        ds2 = .slqm. (ZB_MX(:,nf)-ZB_GX(:,n))   !距离
                        delt = (ds+ds2)/ds2
                    endif
                endif
            endif

	        do kj = 1,5     !循环五个变量
	            phai = dble(1)
                delt2 = dsign(dabs(dQf(kj))+eps,dQf(kj))
                
                if(delt2 > 0.) delt1 = QMax(kj)-YSBL(kj,m)
                if(delt2 < 0.) delt1 = QMin(kj)-YSBL(kj,m)

                !Barth&Jespersen限制器
                if(XZQLX == 1) phai = dmin1(phai,delt1/delt2)    

                !Venkatakrishnan限制器
                if(XZQLX == 2) phai = (delt1*delt1+e2+delt*delt2*delt1)/(delt1*delt1+delt*delt2*delt2+delt1*delt2+e2)  

                XZQ(kj,m) = dmin1(XZQ(kj,m),phai)
            enddo
            
        enddo
        
    enddo
    !$OMP END PARALLEL DO
end subroutine SlopeLimiter
