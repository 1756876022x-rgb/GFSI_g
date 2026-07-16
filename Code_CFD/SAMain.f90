

!求解SA一方程模型
!CZ_NS(1,m)为CZ_SA; CZ_NS(3:5,m)为Vc的空间导数
subroutine SASolver()
    use MODULE_CFD
    implicit none
    real*8 Tm,CMu,gama,fv1,VcF,czSum,FQSAM,eps,vctrSum(2:4)
    integer j,k,m,n,nf,mf,nn

    !$OMP PARALLEL NUM_THREADS(JCZS)
    
    !Green-Gauss公式计算空间导数
    !$OMP DO PRIVATE(n,nf,VcF,vctrSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        vctrSum(:) = 0. !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = WGSYLJ(j)

            !计算面心值，同时处理边界条件
            if(n > 0) then
                if(SFKY_WG(n) /= 0) then    !计算面心值  !Liao
                    VcF = VC(m)
                else
                    VcF = (VC(m)+VC(n))/2.
                endif
            endif
            if((n < 0) .and. (n > -101)) VcF = 0.   !处理边界条件
            if((n < -100) .and. (n > -200)) VcF = VCFLOW
            if((n < -200) .and. (n > -300)) VcF = VC(m)
            if((n < -300) .and. (n > -500)) VcF = VCFLOW

            !默认面法向由网格MLJWG(1,nf)指向网格MLJWG(2,nf)
            if(m == MLJWG(1,nf)) vctrSum(:) = vctrSum(:)+VcF*FXSL_MX(:,nf)
            if(m == MLJWG(2,nf)) vctrSum(:) = vctrSum(:)-VcF*FXSL_MX(:,nf)
        enddo

        !Green-Gauss
        CZ_NS(3:5,m) = vctrSum(:)/WGTJ(m)
    enddo
    !$OMP END DO
    
    !求解残值,变量借用
    !$OMP DO PRIVATE(FQSAM)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        call CalResidSA(m,FQSAM)    !计算残值
	    CZ_NS(1,m) = FQSAM          !变量借用
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !开始时间推进
    !$OMP PARALLEL DO PRIVATE(VcF,eps,FQSAM) NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !计算残值对工作变量的数值导数
        !在VC(m)上增加eps求得的残值减去原始残值

        VcF = VC(m)
	    eps = dmax1(VcF/100.,dble(1.E-4))
	    VC(m) = VcF+eps
	    call CalResidSA(m,FQSAM)
	    VC(m) = VcF

        eps = (FQSAM-CZ_NS(1,m))/eps/YSBL(1,m)
        CZ_NS(1,m) = CZ_NS(1,m)/(DDSJBC(m)-eps)
    enddo
    !$OMP END PARALLEL DO

    
    !$OMP PARALLEL NUM_THREADS(JCZS)
    
    !施加残值限制
    !$OMP DO PRIVATE(n,nn,czSum)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !如果当前网格残值异常，取周围网格残值的平均，避免出现局部极值
        if(isnan(CZ_NS(1,m))) then
            nn = 0; czSum = 0.  !赋初值
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
	            n = WGSYLJ(j)
                if(n < 0) cycle
                if(SFKY_WG(n) /= 0) cycle
    	        if(isnan(CZ_NS(1,n))) cycle
    	        nn = nn+1; czSum = czSum+CZ_NS(1,n)
	        enddo

            if(nn > 0) then
                CZ_NS(1,m) = czSum/nn
            else
                CZ_NS(1,m) = 0. !如果未搜索到周围正常网格，则值残值为零
            endif
	    endif

        czSum = dmin1(VC(m)/100, dble(10))
        CZ_NS(1,m) =  dmax1(dmin1(CZ_NS(1,m),czSum),-czSum) !施加限制
    enddo
    !$OMP END DO

    !更新工作变量
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        VC(m) = VC(m)+CZ_NS(1,m)/YSBL(1,m)
	    VC(m) = dmax1(VC(m),dble(1.E-20))  !工作变量非负的限制
    enddo
    !$OMP END DO

    !计算格心湍流粘性系数
    !$OMP DO PRIVATE(Tm,CMu,gama,fv1)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
        CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)
        gama = YSBL(1,m)*VC(m)/CMu
	    fv1 = 1.+((CV1_SA/gama)**3)
        TLNX(m) = dmin1(YSBL(1,m)*VC(m)/fv1,dble(1.E+5))
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !残差统计初始化
    if(WGTSDQ == 1) then
        ZDCZ_SA = 0.; PJCZ_SA = 0.; PJCZ_SA2 = 0.
    endif

    !计算最大残值和平均残值
    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO REDUCTION(max: ZDCZ_SA)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
	    if(SFKY_WG(m) == 0) ZDCZ_SA = dmax1(ZDCZ_SA, dabs(CZ_NS(1,m)))   
    enddo
    !$OMP END DO
    !$OMP DO REDUCTION(+: PJCZ_SA,PJCZ_SA2)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
	    PJCZ_SA = PJCZ_SA+dabs(CZ_NS(1,m))   
	    PJCZ_SA2 = PJCZ_SA2+CZ_NS(1,m)*CZ_NS(1,m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    if(WGTSDQ == WGTSZS) then
        nf = 0
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) == 0) nf = nf+1
        enddo
        PJCZ_SA = PJCZ_SA/nf; PJCZ_SA2 = dsqrt(PJCZ_SA2/nf)
    endif
end subroutine SASolver
