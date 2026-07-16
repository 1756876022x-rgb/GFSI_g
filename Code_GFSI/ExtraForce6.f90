

!计算边界所受到的外力和
subroutine ExtraForce6(k6)
    use MODULE_GFSI
    implicit none
    integer, intent(in) :: k6    !定义变量
    integer i,k
    real*8 vctr(2:4)



    GYWL6(:) = 0.

    call TransMatrix1(k6) !计算由惯性系到非惯性系的变换矩阵
    call TransMatrix2(k6) !计算由非惯性系到惯性系的变换矩阵

    !计算弹射力
    do k = 1,TSDZS6(k6)
        vctr(:) = GYWY6(1:3,k6)    !相对于初始弹射点的质心位移
        do i = 2,4
            vctr(i) = vctr(i)+(BHJZ2_SDOF(:,i) .sldj. TSDZB6(:,k,k6))    !加上转动
            if(((TSJL6(i,k,k6) > 0.) .and. (vctr(i) < TSJL6(i,k,k6))) .or. &
               ((TSJL6(i,k,k6) < 0.) .and. (vctr(i) > TSJL6(i,k,k6)))) then
                vctr(i) = 1.1E+10
                GYWL6(i-1) = GYWL6(i-1)+TSL6(i,k,k6)     !加上弹射力
            endif
        enddo

        !加上弹射力矩
        if((vctr(3) > 1.E+10) .or. (vctr(4) > 1.E+10)) GYWL6(4:6) = GYWL6(4:6)+BHJZ2_SDOF(2,2:4)*TSLJ6(2,k,k6)
        if((vctr(2) > 1.E+10) .or. (vctr(4) > 1.E+10)) GYWL6(4:6) = GYWL6(4:6)+BHJZ2_SDOF(3,2:4)*TSLJ6(3,k,k6)
        if((vctr(2) > 1.E+10) .or. (vctr(3) > 1.E+10)) GYWL6(4:6) = GYWL6(4:6)+BHJZ2_SDOF(4,2:4)*TSLJ6(4,k,k6)
    enddo


    !计算重力
    GYWL6(1:3) = GYWL6(1:3)+GTZL6(k6)*9.8*ZLFX6(:,k6)
end subroutine ExtraForce6
