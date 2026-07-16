

!结构方程的时域求解
subroutine TimeMarch(k)
    use MODULE_GFSI
    implicit none
	integer i,j,k    !定义变量


    !计算、保存广义气动力以便插值
    GYQDL(:,1) = GYQDL(:,2)
    GYQDL(:,2) = GYQDL(:,3)
    GYQDL(:,3) = GYQDL(:,4)
    call GeneralForce(k)        !计算广义气动力GYQDL(:,4)


    !静气弹
    if(JSFS == 3) then
        do i=1,ZXZS
            GYWY(i) = (1.d0 - JQXS) * GYWY(i) + JQXS * GYQDL(i,4) / GYGD(i,i)
        enddo
        return
    endif
    

    !计算、保存广义函数f值,以便线性多步法推进
    GYHS(:,1) = GYHS(:,2)
    GYHS(:,2) = GYHS(:,3)
    GYHS(:,3) = GYHS(:,4)
    do i = 1,ZXZS2    !循环每个分量进行矩阵计算
	    GYHS(i,4) = 0.
        do j = 1,ZXZS2    !循环每个分量
		    GYHS(i,4) = GYHS(i,4)+AMATRIX(j,i)*GYWY(j)
	    enddo
	    do j = 1,ZXZS    !循环每个分量
		    GYHS(i,4) = GYHS(i,4)+BMATRIX(j,i)*GYQDL(j,4)
	    enddo	
    enddo


    !开始时域推进
    if(SSJBS <= DCDDCS) then
        do i = 1,ZXZS
		    GYWY(i) = (1.d0 - JQXS) * GYWY(i) + JQXS * GYQDL(i,4) / GYGD(i,i)
        enddo
! 	    if(SSJBS == DCDDCS) GYWY((ZXZS+1) : ZXZS2) = 0.001      !给速度一个扰动
 	    if(SSJBS == DCDDCS) GYWY(ZXZS+1) = 0.002          !给速度一个扰动
 	    if(SSJBS == DCDDCS) GYWY(ZXZS+2) = -0.0002       !给速度一个扰动

    elseif (SSJBS <= DCDDCS+7) then
        call SILMS1()        !半隐式的线性多步法
    else
        if(SJJD_FSI == 1) call SILMS1()        !半隐式的线性多步法
        if(SJJD_FSI == 2) call SILMS2()
	    if(SJJD_FSI == 4) call SILMS4()
    endif
end subroutine TimeMarch
