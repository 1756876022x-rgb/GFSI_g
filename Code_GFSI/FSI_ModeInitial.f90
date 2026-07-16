

!计算一些基本参数,将CSD的模态插值到CFD网格
subroutine FSI_ModeInitial(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
	integer i,j,k,m,i2
	real*8 Pai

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

    !续算读初值
    if(SSJBS == SSJBS0 + 1) then
            
        allocate(FSI_BJ(k6)%GYWY_SAVE(ZXZS2))
        allocate(FSI_BJ(k6)%GYHS_SAVE(ZXZS2,4))
        allocate(FSI_BJ(k6)%GYQDL_SAVE(ZXZS,4))

        if(SFXS /= 0 .and. SSJBS > DCDDCS) then
            open(1,file = VALUENAME(k6),form = 'unformatted')    !读取初值
            read(1) FSI_BJ(k6)%GYWY_SAVE(:)
            read(1) FSI_BJ(k6)%GYHS_SAVE(:,:)
            read(1) FSI_BJ(k6)%GYQDL_SAVE(:,:)
            close(1)
        else
            FSI_BJ(k6)%GYWY_SAVE(:) = 0
            FSI_BJ(k6)%GYHS_SAVE(:,:) = 0
            FSI_BJ(k6)%GYQDL_SAVE(:,:) = 0
        endif

    !使用已有值
    else
    endif

    if(SSJBS > 1) then
        GYWY(:) = FSI_BJ(k6)%GYWY_SAVE(:)
        GYHS(:,:) = FSI_BJ(k6)%GYHS_SAVE(:,:)
        GYQDL(:,:) = FSI_BJ(k6)%GYQDL_SAVE(:,:)
    endif
end subroutine FSI_ModeInitial
