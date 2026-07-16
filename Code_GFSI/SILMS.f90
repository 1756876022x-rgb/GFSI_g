

!采用半隐式的线性多步法(SILMS, Semi-Implicit Linear Multi_Step)进行结构动力学方程的求解
subroutine SILMS1()
    use MODULE_GFSI
    implicit none
	real*8 GYWY0(ZXZS2),Fi,xi,dxMax    !定义变量
	integer i,j,iMax


    GYWY0(:) = GYWY(:)  !显式推进
    do i = 1,ZXZS2
	    GYWY(i) = GYWY0(i)+DTREAL_CSD*GYHS(i,4)
    enddo
    GYQDL(:,1) = GYQDL(:,4)  

    !隐式推进
    iMax = 0
    do while(iMax < 10000)
	    iMax = iMax+1

		dxMax = 0.
		do i = 1,ZXZS2    !循环每个分量进行矩阵计算
            Fi = 0.
	        do j = 1,ZXZS2    !循环每个分量
			    Fi = Fi+AMATRIX(j,i)*GYWY(j)
		    enddo
            do j = 1,ZXZS    !循环每个分量
	            Fi = Fi+BMATRIX(j,i)*GYQDL(j,1)
	        enddo

	  	    xi = GYWY0(i)+DTREAL_CSD*Fi    !中间变量
		    dxMax = dmax1(dxMax,dabs(GYWY(i)-xi))
            GYWY(i) = xi
		enddo    !循环每个分量进行矩阵计算

		if(dxMax < 1.E-5) exit    !满足精度要求则退出
    enddo
end subroutine SILMS1


subroutine SILMS2()
    use MODULE_GFSI
    implicit none
	real*8 GYWY0(ZXZS2),Fi,xi,dxMax    !定义变量
	integer i,j,iMax


    GYWY0(:) = GYWY(:)  !显式推进
    do i = 1,ZXZS2
	    GYWY(i) = GYWY0(i)+DTREAL_CSD*(3.*GYHS(i,4)-GYHS(i,3))/2.
    enddo
    do i = 1,ZXZS
	    GYQDL(i,1) = GYQDL(i,2)-3.*GYQDL(i,3)+3.*GYQDL(i,4)      !气动力插值
    enddo

    !隐式推进
    iMax = 0
    do while(iMax < 10000)
	    iMax = iMax+1

		dxMax = 0.
		do i = 1,ZXZS2    !循环每个分量进行矩阵计算
            Fi = 0.
	        do j = 1,ZXZS2    !循环每个分量
			    Fi = Fi+AMATRIX(j,i)*GYWY(j)
		    enddo
            do j = 1,ZXZS    !循环每个分量
	            Fi = Fi+BMATRIX(j,i)*GYQDL(j,1)
	        enddo

	  	    xi = GYWY0(i)+DTREAL_CSD*(Fi+GYHS(i,4))/2.    !中间变量
		    dxMax = dmax1(dxMax,dabs(GYWY(i)-xi))
            GYWY(i) = xi
		enddo    !循环每个分量进行矩阵计算

		if(dxMax < 1.E-5) exit    !满足精度要求则退出
    enddo
end subroutine SILMS2


subroutine SILMS4()
    use MODULE_GFSI
    implicit none
	real*8 GYWY0(ZXZS2),Fi,xi,dxMax    !定义变量
	integer i,j,iMax


    GYWY0(:) = GYWY(:)  !显式推进
    do i = 1,ZXZS2
        GYWY(i) = GYWY0(i)+DTREAL_CSD*(55.*GYHS(i,4)-59.*GYHS(i,3)+37.*GYHS(i,2)-9.*GYHS(i,1))/24.
    enddo
    do i = 1,ZXZS
 	    GYQDL(i,1) = 4.*GYQDL(i,4)-6.*GYQDL(i,3)+4.*GYQDL(i,2)-GYQDL(i,1)
    enddo

    !隐式推进
    iMax = 0
    do while(iMax < 10000)
		iMax = iMax+1

		dxMax = 0.
		do i = 1,ZXZS2    !循环每个分量进行矩阵计算
		    Fi = 0.
	        do j = 1,ZXZS2    !循环每个分量
                Fi = Fi+AMATRIX(j,i)*GYWY(j)
	        enddo
            do j = 1,ZXZS    !循环每个分量
	            Fi = Fi+BMATRIX(j,i)*GYQDL(j,1)
	        enddo	

 		    xi = GYWY0(i)+DTREAL_CSD*(9.*Fi+19.*GYHS(i,4)-5.*GYHS(i,3)+GYHS(i,2))/24.    !中间变量
		    dxMax = dmax1(dxMax,dabs(GYWY(i)-xi))
            GYWY(i) = xi
		enddo    !循环每个分量进行矩阵计算

		if(dxMax < 1.E-5) exit    !满足精度要求则退出
    enddo
end subroutine SILMS4
