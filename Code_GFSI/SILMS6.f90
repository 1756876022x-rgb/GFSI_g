

!采用半隐式的线性多步法(SILMS, Semi-Implicit Linear Multi_Step)进行六自由度运动方程的求解
subroutine SILMS1_SDOF(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
	real*8 GYWY0(12),xi,dxMax
	integer i,j,iMax


    !显式推进
    GYWY0(:) = GYWY6(:,k6)
    do i = 1,12
	    GYWY6(i,k6) = GYWY0(i)+DTREAL_SDOF*GYHS6(i,4,k6)
    enddo


    !隐式推进
    iMax = 0; GYHS6(:,1,k6) = GYHS6(:,4,k6); GYQDL6(:,4,k6) = GYQDL6_CZ(:)
    do while(iMax < 10000)
	    iMax = iMax+1


        call CalFunction6(k6)         !计算广义函数GYHS6(:,4,k6)

		dxMax = 0.
		do i = 1,12    !循环每个分量
	  	    xi = GYWY0(i)+DTREAL_SDOF*GYHS6(i,4,k6)
		    dxMax = dmax1(dxMax,dabs(GYWY6(i,k6)-xi))
            GYWY6(i,k6) = xi
		enddo    !循环每个分量

		if(dxMax < 1.E-5) exit    !满足精度则跳出
    enddo
    GYHS6(:,4,k6) = GYHS6(:,1,k6)
end subroutine SILMS1_SDOF


subroutine SILMS2_SDOF(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
	real*8 GYWY0(12),xi,dxMax
	integer i,j,iMax


    !显式推进
    GYWY0(:) = GYWY6(:,k6)
    do i = 1,12
	    GYWY6(i,k6) = GYWY0(i)+DTREAL_SDOF*(3.*GYHS6(i,4,k6)-GYHS6(i,3,k6))/2.
    enddo


    !隐式推进
    iMax = 0; GYHS6(:,1,k6) = GYHS6(:,4,k6); GYQDL6(:,4,k6) = GYQDL6_CZ(:)
    do while(iMax < 10000)
	    iMax = iMax+1


        call CalFunction6(k6)         !计算广义函数GYHS6(:,4,k6)

		dxMax = 0.
		do i = 1,12    !循环每个分量
	  	    xi = GYWY0(i)+DTREAL_SDOF*(GYHS6(i,4,k6)+GYHS6(i,1,k6))/2.
		    dxMax = dmax1(dxMax,dabs(GYWY6(i,k6)-xi))
            GYWY6(i,k6) = xi
		enddo    !循环每个分量

		if(dxMax < 1.E-5) exit    !满足精度则跳出
    enddo
    GYHS6(:,4,k6) = GYHS6(:,1,k6)
end subroutine SILMS2_SDOF


!The four_order hybrid predictor_corector mathod
subroutine SILMS4_SDOF(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
	real*8 GYWY0(12),GYQDL0(6),xi,dxMax
	integer i,j,iMax


    !显式推进
    GYWY0(:) = GYWY6(:,k6)
    do i = 1,12
        GYWY6(i,k6) = GYWY0(i)+DTREAL_SDOF*(55.*GYHS6(i,4,k6)-59.*GYHS6(i,3,k6)   &
                                                                               +37.*GYHS6(i,2,k6)-9.*GYHS6(i,1,k6))/24.
    enddo


    !隐式推进
    iMax = 0; GYHS6(:,1,k6) = GYHS6(:,4,k6); GYQDL6(:,4,k6) = GYQDL6_CZ(:)
    do while(iMax < 10000)
		iMax = iMax+1


        call CalFunction6(k6)         !计算广义函数GYHS6(:,4,k6)

		dxMax = 0.
		do i = 1,12    !循环每个分量
 		    xi = GYWY0(i)+DTREAL_SDOF*(9.*GYHS6(i,4,k6)+19.*GYHS6(i,1,k6)-5.*GYHS6(i,3,k6)+GYHS6(i,2,k6))/24.
		    dxMax = dmax1(dxMax,dabs(GYWY6(i,k6)-xi))
            GYWY6(i,k6) = xi
		enddo    !循环每个分量

		if(dxMax < 1.E-5) exit    !满足精度则跳出
    enddo
    GYHS6(:,4,k6) = GYHS6(:,1,k6)
end subroutine SILMS4_SDOF
