

!基于模态的气弹
!注意: 气弹部分采用的是有量纲的计算
subroutine FSI_Mode()
    use MODULE_GFSI
    implicit none
	integer i,i0,ib,k6,j    !定义变量
    real*8 Pai
    character(LEN=100) filename
    
    if(SSJBS == SSJBS0 + 1) then

        !DTREAL
        DTREAL_CSD = 10086

        do k6=1,BJZS_FSI

            !读取CFD网格的振型信息
            open(1,file = trim(MODENAME(k6)))
            read(1,*) ZXZS    !读取振型
            ZXZS2 = 2*ZXZS; ZXZS3 = ZXZS*3
            allocate(GYZL(ZXZS,ZXZS),GYGD(ZXZS,ZXZS),PLSL(ZXZS))    !分配空间
            GYZL(:,:) = 0.; GYGD(:,:) = 0.; PLSL(:) = 0.
            allocate(GYWY(ZXZS2),AMATRIX(ZXZS2,ZXZS2),BMATRIX(ZXZS,ZXZS2),GYHS(ZXZS2,4),GYQDL(ZXZS,4))    !分配空间
            GYWY(:) = 0.; AMATRIX(:,:) = 0.; BMATRIX(:,:) = 0.;GYHS(:,:) = 0.; GYQDL(:,:) = 0.
            allocate(JGZX_CFD(ZXZS3,JDZS_BJ(BJFB_FSI(BJZS_FSI)))); JGZX_CFD(:,:) = 0.    !分配空间
            do i = 1,ZXZS
	            read(1,*) (GYZL(j,i), j = 1,ZXZS)
            enddo
            do i = 1,ZXZS2    !读取A和B
	            read(1,*) (AMATRIX(j,i), j = 1,ZXZS2)
	            read(1,*) (BMATRIX(j,i), j = 1,ZXZS)
            enddo
            do i = 1,ZXZS
	            read(1,*) PLSL(i)    !读取频率
                GYGD(i,i) = GYZL(i,i)*PLSL(i)*PLSL(i)
	            do j = JDZS_BJ(BJFB_FSI(k6)-1)+1,JDZS_BJ(BJFB_FSI(k6)) !读取结构振型
		            read(1,*) JGZX_CFD(3*i-2 : 3*i, j)
	            enddo
            enddo
            close(1)

            !计算结构运动的时间步长,以最高频率为准
            Pai = dacos(dble(-1))
            DTREAL_CSD = min((2.*Pai)/PLSL(ZXZS)/DDCSMZQ,DTREAL_CSD)
            
            !释放内存
            deallocate(GYZL,GYGD,PLSL,JGZX_CFD)
            deallocate(GYWY,AMATRIX,BMATRIX,GYHS,GYQDL)
        enddo

    endif

    TOTAL_TIME = TOTAL_TIME+DTREAL_CSD
    
    do k6 = 1,BJZS_FSI
        call FSI_ModeInitial(k6)   !读取计算一些基本参数

        call TimeMarch(k6)          !求解结构方程


        !将广义位移插值到CFD网格
        do ib = JDZS_BJ(BJFB_FSI(k6)-1)+1,JDZS_BJ(BJFB_FSI(k6))
            i0 = JD_BJDYJD(ib)
            do i = 1,ZXZS
                ZB_JD0(:,i0) = ZB_JD0(:,i0)+JGZX_CFD(3*i-2 : 3*i, ib)*GYWY(i)
            enddo
        enddo


        !输出文件给Tecplot
        if(SSJBS > 0) then
            write(filename,*) k6
            write(filename,*) './Output/GeneralDisplacement_',trim(adjustl(filename)),'.plt'
            open(1,file = filename,position = 'append')    !广义位移
            write(1,"(99(E13.6,2X))") TOTAL_TIME,GYWY(1:ZXZS)
            close(1)

            write(filename,*) k6
            write(filename,*) './Output/GeneralForce_',trim(adjustl(filename)),'.plt'
            open(1,file = filename,position = 'append')    !广义力
            write(1,"(99(E13.6,2X))") TOTAL_TIME,GYQDL(1:ZXZS,4)
            close(1)

            write(filename,*) k6
            write(filename,*) './Output/GeneralVelocity_',trim(adjustl(filename)),'.plt'
            open(1,file = filename,position = 'append')    !广义速度
            write(1,"(99(E13.6,2X))") TOTAL_TIME,GYWY(ZXZS+1:ZXZS2)
            close(1)
        endif

        FSI_BJ(k6)%GYWY_SAVE(:) = GYWY(:)
        FSI_BJ(k6)%GYHS_SAVE(:,:) = GYHS(:,:)
        FSI_BJ(k6)%GYQDL_SAVE(:,:) = GYQDL(:,:)

        !保存
        if(savedata /= 0) then
            open(1,file = VALUENAME(k6),form = 'unformatted')
            write(1) FSI_BJ(k6)%GYWY_SAVE(:)
            write(1) FSI_BJ(k6)%GYHS_SAVE(:,:) 
            write(1) FSI_BJ(k6)%GYQDL_SAVE(:,:)
            close(1)
        endif

        !释放内存
        deallocate(GYZL,GYGD,PLSL,JGZX_CFD)
        deallocate(GYWY,AMATRIX,BMATRIX,GYHS,GYQDL)
    enddo
end subroutine FSI_Mode
