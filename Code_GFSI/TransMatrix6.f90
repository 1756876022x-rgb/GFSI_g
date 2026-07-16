

!变换矩阵,由惯性系到非惯性系,各变量根据公式计算,无需进一步说明
subroutine TransMatrix1(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量

    BHJZ1_SDOF(2,2) = (dcos(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))
    BHJZ1_SDOF(3,2) = (dcos(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))
    BHJZ1_SDOF(4,2) = -(dsin(GYWY6(5,k6)))

    BHJZ1_SDOF(2,3) = -(dcos(GYWY6(4,k6)))*(dsin(GYWY6(6,k6)))+(dsin(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))
    BHJZ1_SDOF(3,3) = (dcos(GYWY6(4,k6)))*(dcos(GYWY6(6,k6)))+(dsin(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))
    BHJZ1_SDOF(4,3) = (dsin(GYWY6(4,k6)))*(dcos(GYWY6(5,k6)))

    BHJZ1_SDOF(2,4) = (dsin(GYWY6(4,k6)))*(dsin(GYWY6(6,k6)))+(dcos(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))
    BHJZ1_SDOF(3,4) = -(dsin(GYWY6(4,k6)))*(dcos(GYWY6(6,k6)))+(dcos(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))
    BHJZ1_SDOF(4,4) = (dcos(GYWY6(4,k6)))*(dcos(GYWY6(5,k6)))
end subroutine TransMatrix1


!变换矩阵,由非惯性系到惯性系
subroutine TransMatrix2(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量

    BHJZ2_SDOF(2,2) = (dcos(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))
    BHJZ2_SDOF(3,2) = -(dcos(GYWY6(4,k6)))*(dsin(GYWY6(6,k6)))+(dsin(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))
    BHJZ2_SDOF(4,2) = (dsin(GYWY6(4,k6)))*(dsin(GYWY6(6,k6)))+(dcos(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dcos(GYWY6(6,k6)))

    BHJZ2_SDOF(2,3) = (dcos(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))
    BHJZ2_SDOF(3,3) = (dcos(GYWY6(4,k6)))*(dcos(GYWY6(6,k6)))+(dsin(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))
    BHJZ2_SDOF(4,3) = -(dsin(GYWY6(4,k6)))*(dcos(GYWY6(6,k6)))+(dcos(GYWY6(4,k6)))*(dsin(GYWY6(5,k6)))*(dsin(GYWY6(6,k6)))

    BHJZ2_SDOF(2,4) = -(dsin(GYWY6(5,k6)))
    BHJZ2_SDOF(3,4) = (dsin(GYWY6(4,k6)))*(dcos(GYWY6(5,k6)))
    BHJZ2_SDOF(4,4) = (dcos(GYWY6(4,k6)))*(dcos(GYWY6(5,k6)))
end subroutine TransMatrix2