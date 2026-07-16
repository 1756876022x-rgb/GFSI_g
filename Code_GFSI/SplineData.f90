

!采用样条方法将CSD的振型插值到CFD网格上
!2012 06 华如豪将其扩展到三维
subroutine Spline_CSD2CFD(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
	real*8 Pai,eps,evs,Xp0,Yp0,Zp0,xw,yw,zw,wSum,w1,w2,w3,aMax,ss
	real*8, allocatable :: abnMatrix(:,:),ymczxs(:,:) !ymczxs样面插值系数
	integer i,j,k,m,i1,i2,i0,j0,JDZS_CSD2,JDZS_CSD3
	integer, allocatable :: Trans(:)

    Pai = dacos(dble(-1))    !赋值
	eps = 1.0E-9      
	evs = 1.0E-3
    JDZS_CSD2 = JDZS_CSD+3
    JDZS_CSD3 = JDZS_CSD+4
	allocate(ymczxs(JDZS_CSD3,ZXZS3))    !分配空间
	ymczxs(:,:) = 0.
	do i = 1,ZXZS3    !样面插值系数赋值
		do j = 1,JDZS_CSD
			ymczxs(j+4,i) = JGZX_CSD(j,i)
		enddo
	enddo


	!计算样面插值的系数
	allocate(abnMatrix(JDZS_CSD3,JDZS_CSD3))
	abnMatrix(:,:) = 0.
	do i = 5,JDZS_CSD3    !计算系数矩阵
		abnMatrix(i,1) = 1.
		abnMatrix(i,2:4) = ZBJD_CSD(2:4,i-4)
	enddo
	do j = 5,JDZS_CSD2    !计算系数矩阵
		do i = j+1,JDZS_CSD3
			w1 = .yspfh. (ZBJD_CSD(2:4,i-4)-ZBJD_CSD(2:4,j-4))    !元素平方和
 			abnMatrix(i,j) = w1*dlog(w1+EVS)
		enddo
	enddo
	do j = 1,JDZS_CSD2    !对称赋值
		do i = j+1,JDZS_CSD3
			abnMatrix(j,i) = abnMatrix(i,j)
		enddo
	enddo


	!求解线性方程组得到系数矩阵
	allocate(Trans(JDZS_CSD3))
	do i = 1,JDZS_CSD3
		Trans(i) = i
	enddo

	do k = 1,JDZS_CSD3
		aMax = 0.    !计算元素的最大值
		do i = k,JDZS_CSD3
			do j = k,JDZS_CSD3
				if(dabs(abnMatrix(i,j)) <= dabs(aMax)) cycle

				aMax = abnMatrix(i,j); i0 = i; j0 = j    !记录
			enddo
		enddo

		if(dabs(aMax) < eps) then
			write(*,*) 'GS3 has no solution!!!!!! '    !方程无解
			pause
!			return
		endif


		if(i0 /=  k) then
			do j = k,JDZS_CSD3
				ss = abnMatrix(k,j); abnMatrix(k,j) = abnMatrix(i0,j); abnMatrix(i0,j) = ss    !元素调换
			enddo
			do j = 1,ZXZS3
				ss = ymczxs(k,j); ymczxs(k,j) = ymczxs(i0,j); ymczxs(i0,j) = ss    !元素调换
			enddo
		endif

		if(j0 /=  k) then
			do i = 1,JDZS_CSD3
				ss = abnMatrix(i,k); abnMatrix(i,k) = abnMatrix(i,j0); abnMatrix(i,j0) = ss    !元素调换
			enddo
			j = Trans(k); Trans(k) = Trans(j0); Trans(j0) = j    !元素调换
		endif

		do i = k+1,JDZS_CSD3    !从k+1开始循环
			ss = abnMatrix(i,k)/aMax
			do j = k+1,JDZS_CSD3    !进行矩阵运算
				abnMatrix(i,j) = abnMatrix(i,j)-ss*abnMatrix(k,j)
			enddo
			do j = 1,ZXZS3
				ymczxs(i,j) = ymczxs(i,j)-ss*ymczxs(k,j)
			enddo
		enddo    !从k+1开始循环
	enddo


	do j = 1,ZXZS3
		ymczxs(JDZS_CSD3,j) = ymczxs(JDZS_CSD3,j)/abnMatrix(JDZS_CSD3,JDZS_CSD3)
	enddo

	do k = JDZS_CSD3-1,1,-1    !从大到小循环
		do i = 1,ZXZS3
			do j = k+1,JDZS_CSD3
				ymczxs(k,i) = ymczxs(k,i)-abnMatrix(k,j)*ymczxs(j,i)    !矩阵运算
			enddo
			ymczxs(k,i) = ymczxs(k,i)/abnMatrix(k,k)
		enddo
	enddo
	do i = 1,JDZS_CSD3    !变换元素顺序
		do j = 1,ZXZS3
			abnMatrix(Trans(i),j) = ymczxs(i,j)    !中间变量
		enddo
	enddo
	ymczxs(1:JDZS_CSD3,1:ZXZS3) = abnMatrix(1:JDZS_CSD3,1:ZXZS3)


	!样面插值时所取的参考坐标点
	Xp0 = 0; Yp0 = 0; Zp0 = 0
	do i = JDZS_BJ(BJFB_FSI(k6)-1)+1,JDZS_BJ(BJFB_FSI(k6))
		xw = ZB_JD0(2,JD_BJDYJD(i))-Xp0; yw = ZB_JD0(3,JD_BJDYJD(i))-Yp0; zw = ZB_JD0(4,JD_BJDYJD(i))-Zp0    !赋值
		do  j = 1,ZXZS3
			wSum = 0.
			do  k = 1,JDZS_CSD    !求和
				w1 = (xw-ZBJD_CSD(2,k))**2+(yw-ZBJD_CSD(3,k))**2+(zw-ZBJD_CSD(4,k))**2
				w2 = dlog(w1+evs)
				wSum = wSum+ymczxs(4+k,j)*w1*w2
			enddo
			JGZX_CFD(j,i) = ymczxs(1,j)+ymczxs(2,j)*xw+ymczxs(3,j)*yw+ymczxs(4,j)*zw+wSum    !得到振型插值结果
		enddo
    enddo


    !释放内存
    deallocate (ymczxs,abnMatrix,Trans)
end subroutine Spline_CSD2CFD
