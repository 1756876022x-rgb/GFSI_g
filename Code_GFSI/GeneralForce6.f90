

!计算边界的气动力
subroutine GeneralForce6(k6)
    use MODULE_GFSI
    implicit none
    integer, intent(in) :: k6    !定义变量
    real*8 dPTao(2:4),vctrMX(2:4),vctr(2:4)
    integer i,k,jb,mb,j
    character(LEN = 100) filename


    !计算广义气动力以便插值
    GYQDL6(:,4,k6) = 0.
    call TransMatrix1(k6)  !计算由惯性系到非惯性系的变换矩阵
    call TransMatrix2(k6)  !计算由非惯性系到惯性系的变换矩阵

    !计算气动力
    j = 0
    
    do k = 1,BJZS_WM    !循环物面
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            j = j + 1
            dPTao(2:4) = PTAO(2:4,j)    !压力矢量与剪切力矢量和

            if(k /= BJFB_SDOF(k6)) cycle


            !计算流体力
	        GYQDL6(1:3,4,k6) = GYQDL6(1:3,4,k6)+dPTao(:)

            vctrMX(:) = 0.
            do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)    !计算流体力矩
                i = JD_BJDYJD(WGSYJD_BJ(jb))
                vctrMX(:) = vctrMX(:)+ZB_JD0(:, i)
            enddo
            vctrMX(:) = vctrMX(:)/(WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1))
            vctrMX(:) = vctrMX(:)-ZXZB6(:,k6)

             !将力臂变换到惯性系下
            vctr(:) = vctrMX(:)
            vctrMX(2) = BHJZ2_SDOF(:,2) .sldj. vctr(:)
            vctrMX(3) = BHJZ2_SDOF(:,3) .sldj. vctr(:)
            vctrMX(4) = BHJZ2_SDOF(:,4) .sldj. vctr(:)

	        GYQDL6(4,4,k6) = GYQDL6(4,4,k6)+(dPTao(4)*vctrMX(3)-dPTao(3)*vctrMX(4))    !广义气动力
	        GYQDL6(5,4,k6) = GYQDL6(5,4,k6)+(dPTao(2)*vctrMX(4)-dPTao(4)*vctrMX(2))
	        GYQDL6(6,4,k6) = GYQDL6(6,4,k6)+(dPTao(3)*vctrMX(2)-dPTao(2)*vctrMX(3))
        enddo
    enddo    !循环物面


    vctr(:) = GYQDL6(4:6,4,k6)
    GYQDL6(4,4,k6) = BHJZ1_SDOF(:,2) .sldj. vctr(:)    !将力矩变换到非惯性系下
    GYQDL6(5,4,k6) = BHJZ1_SDOF(:,3) .sldj. vctr(:)
    GYQDL6(6,4,k6) = BHJZ1_SDOF(:,4) .sldj. vctr(:)
    GYQDL6(:,4,k6) = GYQDL6(:,4,k6)*LLDY

    !输出广义气动力
    write(filename,*) k6
    write(filename,*) './Output/GeneralForce_',trim(adjustl(filename)),'.plt'
    open(1,file = filename,position = 'append')
    write(1,"(6(E13.6,2X))") TOTAL_TIME,GYQDL6(:,4,k6)
    close(1)


    !对气动力进行插值得到下一步的值
    if(SSJBS <= 2) then
        GYQDL6_CZ(:) = GYQDL6(:,4,k6)
    elseif(SSJBS <= 4) then    !不同实时间步的精度选择
        if(SJJD_SDOF == 1) GYQDL6_CZ(:) = GYQDL6(:,4,k6)
        if(SJJD_SDOF == 2) GYQDL6_CZ(:) = 3.*GYQDL6(:,4,k6)-3.*GYQDL6(:,3,k6)+GYQDL6(:,2,k6)
    else    !不同实时间步的精度选择
        if(SJJD_SDOF == 1) GYQDL6_CZ(:) = GYQDL6(:,4,k6)
        if(SJJD_SDOF == 2) GYQDL6_CZ(:) = 3.*GYQDL6(:,4,k6)-3.*GYQDL6(:,3,k6)+GYQDL6(:,2,k6)
        if(SJJD_SDOF == 4) GYQDL6_CZ(:) = 4.*GYQDL6(:,4,k6)-6.*GYQDL6(:,3,k6)+4.*GYQDL6(:,2,k6)-GYQDL6(:,1,k6)
    endif

    !保存广义气动力以便插值
    GYQDL6(:,1,k6) = GYQDL6(:,2,k6)
    GYQDL6(:,2,k6) = GYQDL6(:,3,k6)
    GYQDL6(:,3,k6) = GYQDL6(:,4,k6)
end subroutine GeneralForce6
