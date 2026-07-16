
!转捩模型的动量雷诺厚度ReTheta的求解程序
!CZ_NS(1,m)为CZ_ReTheta2; CZ_NS(3:5,m)为RETHETA2的空间导数
subroutine ReThetaSolver()
    use MODULE_CFD
    implicit none
    real*8 eps,ReThetaF,ReThetaTm,FQReThetaM,czSum,vctrSum(2:4)
    integer j,k,m,n,nf,mf,nn


    !$OMP PARALLEL NUM_THREADS(JCZS)

    !先计算空间导数
    !$OMP DO PRIVATE(n,nf,ReThetaF,vctrSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        vctrSum(:) = 0. !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = WGSYLJ(j)

            if(n > 0) then
                if((SFKY_WG(n) == 0) .or. (SFKY_WG(n) > 1))  then
                    ReThetaF = (RETHETA2(m)+RETHETA2(n))/2. !算术平均
                else
                    ReThetaF = RETHETA2(m)
                endif
            endif
            if((n < 0) .and. (n > -101)) ReThetaF = 0.  !处理边界
            if((n < -100) .and. (n > -200)) ReThetaF = RETHETA2(m)  
            if((n < -200) .and. (n > -300)) ReThetaF = RETHETA2(m)
            if((n < -300) .and. (n > -500)) ReThetaF = RETHETA2(m)

            if(m == MLJWG(1,nf)) vctrSum(:) = vctrSum(:)+ReThetaF*FXSL_MX(:,nf) !求和
            if(m == MLJWG(2,nf)) vctrSum(:) = vctrSum(:)-ReThetaF*FXSL_MX(:,nf)
        enddo

        CZ_NS(3:5,m) = vctrSum(:)/WGTJ(m)
    enddo
    !$OMP END DO


    !求解残值,并计算导数CZ_VC2,变量借用
    !$OMP DO PRIVATE(eps,ReThetaF,ReThetaTm,FQReThetaM)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !采用数值方法计算导数

        call CalResidReTheta(m,0,ReThetaTm,FQReThetaM)    !计算残值
	    CZ_NS(1,m) = FQReThetaM

        ReThetaF = RETHETA2(m)
	    eps = dmax1(ReThetaF/100.,dble(1.E-4))
	    RETHETA2(m) = ReThetaF+eps
	    call CalResidReTheta(m,1,ReThetaTm,FQReThetaM)    !计算残值 
	    RETHETA2(m) = ReThetaF

        CZ_NS(2,m) = (FQReThetaM-CZ_NS(1,m))/eps/YSBL(1,m)   !变量借用
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    !!加入非定常项
    !if(SSJBS > DCDDCS) then
    !    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    !    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
    !        if(SFKY_WG(m) /= 0) cycle
    !        CZ_NS(1,m) = CZ_NS(1,m)-(3*YSBL(1,m)*RETHETA2(m)*WGTJ(m)-4*YSBL1(1,m)*RETHETA21(m)*WGTJ1(m)+ &
    !                                                            YSBL2(1,m)*RETHETA22(m)*WGTJ2(m))/2./DTREAL
    !    enddo
    !    !$OMP END PARALLEL DO 
    !endif


    !进行时间推进
    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
	    if(SFKY_WG(m) == 0) CZ_NS(1,m) = CZ_NS(1,m)/(DDSJBC(m)/100-CZ_NS(2,m))
    enddo
    !$OMP END PARALLEL DO


    !$OMP PARALLEL NUM_THREADS(JCZS)

    !施加残值限制
    !$OMP DO PRIVATE(n,nn,czSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(isnan(CZ_NS(1,m))) then
            nn = 0; czSum = 0.  !赋初值
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	            n = WGSYLJ(j); if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle
    	        if(isnan(CZ_NS(1,n))) cycle
    	        nn = nn+1; czSum = czSum+CZ_NS(1,n)
	        enddo

            if(nn > 0) then
                CZ_NS(1,m) = czSum/nn   !平均
            else
                CZ_NS(1,m) = 0.
            endif
	    endif

        czSum = dmin1(RETHETA2(m)/10, dble(200))
        CZ_NS(1,m) =  dmax1(dmin1(CZ_NS(1,m),czSum),-czSum) !施加限制
    enddo
    !$OMP END DO


    !更新工作变量
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        RETHETA2(m) = RETHETA2(m)+CZ_NS(1,m)/YSBL(1,m)
	    RETHETA2(m) = dmax1(RETHETA2(m),dble(1.E-20))
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    if(WGTSDQ == 1) then
        ZDCZ_RE = 0.; PJCZ_RE = 0.; PJCZ_RE2 = 0.
    endif

    !计算最大残值和平均残值
    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO REDUCTION(max: ZDCZ_RE)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) == 0) ZDCZ_RE = dmax1(ZDCZ_RE, dabs(CZ_NS(1,m)))   
    enddo
    !$OMP END DO
    !$OMP DO REDUCTION(+: PJCZ_RE,PJCZ_RE2)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
	    PJCZ_RE = PJCZ_RE+dabs(CZ_NS(1,m))   
	    PJCZ_RE2 = PJCZ_RE2+CZ_NS(1,m)*CZ_NS(1,m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    if(WGTSDQ == WGTSZS) then
        nf = 0
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) == 0) nf = nf+1
        enddo
        PJCZ_RE = PJCZ_RE/nf; PJCZ_RE2 = dsqrt(PJCZ_RE2/nf)
    endif
end subroutine ReThetaSolver
