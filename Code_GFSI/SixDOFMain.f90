

!6DOF方程求解的主程序
subroutine SixDOFMain()
    use MODULE_GFSI
    implicit none
    integer i,k6    !定义变量
    real*8 vctr(2:4)
    character(LEN = 100) filename

    do k6 = 1,BJZS_SDOF
        GYWY6(:,k6) = SDOF_BJ(k6)%GYWY_SAVE(:)
        GYHS6(:,:,k6) = SDOF_BJ(k6)%GYHS_SAVE(:,:)
        GYQDL6(:,:,k6) = SDOF_BJ(k6)%GYQDL_SAVE(:,:)
    enddo
    
    do k6 = 1,BJZS_SDOF        
        
        !求解结构方程
        call TimeMarch6(k6)


        !将广义位移插值到CFD网格
        call TransMatrix2(k6) !计算由非惯性系到惯性系的变换矩阵


        !先旋转
        do i = JDZS(WGFB_SDOF(k6)-1)+1,JDZS(WGFB_SDOF(k6))
            vctr(:) = ZB_JD0(:,i)-ZXZB6(:,k6)
            ZB_JD0(2,i) = ZXZB6(2,k6)+(BHJZ2_SDOF(:,2) .sldj. vctr(:))    !计算三个坐标
            ZB_JD0(3,i) = ZXZB6(3,k6)+(BHJZ2_SDOF(:,3) .sldj. vctr(:))
            ZB_JD0(4,i) = ZXZB6(4,k6)+(BHJZ2_SDOF(:,4) .sldj. vctr(:))
        enddo

        !再平移
        do i = JDZS(WGFB_SDOF(k6)-1)+1,JDZS(WGFB_SDOF(k6))
            ZB_JD0(:,i) = ZB_JD0(:,i)+GYWY6(1:3,k6)
        enddo
    enddo

    TOTAL_TIME = TOTAL_TIME+DTREAL_SDOF    !求和

    !输出文件给Tecplot
    do k6 = 1,BJZS_SDOF
        write(filename,*) k6
        write(filename,*) './Output/GeneralDisplacement_',trim(adjustl(filename)),'.plt'
        open(1,file = filename,position = 'append')  !位移文件
        write(1,"(6(E13.6,2X))") TOTAL_TIME,GYWY6(1:6,k6)
        close(1)

        write(filename,*) k6
        write(filename,*) './Output/GeneralVelocity_',trim(adjustl(filename)),'.plt'
        open(1,file = filename,position = 'append')    !速度文件
        write(1,"(6(E13.6,2X))") TOTAL_TIME,GYWY6(7:12,k6)
        close(1)
    enddo

    !保存1
    do k6 = 1,BJZS_SDOF
        SDOF_BJ(k6)%GYWY_SAVE(:) = GYWY6(:,k6)
        SDOF_BJ(k6)%GYHS_SAVE(:,:) = GYHS6(:,:,k6)
        SDOF_BJ(k6)%GYQDL_SAVE(:,:) = GYQDL6(:,:,k6)
    enddo

    !保存2
    if(savedata /= 0) then
        do k6 = 1,BJZS_SDOF
            open(1,file = SDOFNAME(k6),form='unformatted')
            write(1) SDOF_BJ(k6)%GYWY_SAVE(:)
            write(1) SDOF_BJ(k6)%GYHS_SAVE(:,:)
            write(1) SDOF_BJ(k6)%GYQDL_SAVE(:,:)
            close(1)    !读取结束
        enddo
    endif
    
end subroutine SixDOFMain
