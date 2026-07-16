

!结构方程的时域求解
subroutine TimeMarch6(k6)
    use MODULE_GFSI
    implicit none
    integer, intent(in) :: k6    !定义变量
	integer i,j



    call GeneralForce6(k6)    !计算、保存广义气动力以便插值
    call ExtraForce6(k6)        !计算第k6段边界所受到的外力和


    !计算、保存广义函数f值,以便线性多步法推进
    GYHS6(:,1,k6) = GYHS6(:,2,k6)
    GYHS6(:,2,k6) = GYHS6(:,3,k6)
    GYHS6(:,3,k6) = GYHS6(:,4,k6)
    call CalFunction6(k6)         !计算广义函数GYHS6(:,4,k6)


    !开始时域推进
    if (SSJBS <= 2) then
        call SILMS1_SDOF(k6)       !半隐式的线性多步法
    elseif (SSJBS <= 4) then
        if(SJJD_SDOF == 1) call SILMS1_SDOF(k6)
        if(SJJD_SDOF == 2) call SILMS2_SDOF(k6)
    else    !如果选择四阶精度
        if(SJJD_SDOF == 1) call SILMS1_SDOF(k6)
        if(SJJD_SDOF == 2) call SILMS2_SDOF(k6)
        if(SJJD_SDOF == 4) call SILMS4_SDOF(k6)
    endif
end subroutine TimeMarch6


!计算函数
subroutine CalFunction6(k6)
    use MODULE_GFSI
    implicit none
	integer, intent (in) :: k6    !定义变量
	integer i


    !for x,y,z
    GYHS6(1:3,4,k6) = GYWY6(7:9,k6)

    !for phi,theta,psi
    GYHS6(4,4,k6) = GYWY6(10,k6)+((dsin(GYWY6(4,k6)))*GYWY6(11,k6) &
                                                            +(dcos(GYWY6(4,k6)))*GYWY6(12,k6))*(dtan(GYWY6(5,k6)))
    GYHS6(5,4,k6) = (dcos(GYWY6(4,k6)))*GYWY6(11,k6)-(dsin(GYWY6(4,k6)))*GYWY6(12,k6)
    GYHS6(6,4,k6) = ((dsin(GYWY6(4,k6)))*GYWY6(11,k6)+(dcos(GYWY6(4,k6)))*GYWY6(12,k6))  &
                                  /(dcos(GYWY6(5,k6)))


    !for Vx,Vy,Vz
    GYHS6(7:9,4,k6) = (GYQDL6(1:3,4,k6)+GYWL6(1:3))/GTZL6(k6)

    !for omega_x,omega_y,omega_z
    GYHS6(10:12,4,k6) = GYQDL6(4:6,4,k6)+GYWL6(4:6)
    GYHS6(10,4,k6) = GYHS6(10,4,k6)+(ZDGL6(3,k6)-ZDGL6(4,k6))*GYWY6(11,k6)*GYWY6(12,k6)
    GYHS6(11,4,k6) = GYHS6(11,4,k6)+(ZDGL6(4,k6)-ZDGL6(2,k6))*GYWY6(10,k6)*GYWY6(12,k6)
    GYHS6(12,4,k6) = GYHS6(12,4,k6)+(ZDGL6(2,k6)-ZDGL6(3,k6))*GYWY6(10,k6)*GYWY6(11,k6)
    GYHS6(10:12,4,k6) = GYHS6(10:12,4,k6)/ZDGL6(2:4,k6)
end subroutine CalFunction6