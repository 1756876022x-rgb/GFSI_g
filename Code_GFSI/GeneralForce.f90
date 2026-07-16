

!计算边界的广义气动力
subroutine GeneralForce(k6)
    use MODULE_GFSI
    implicit none
    integer, intent (in) :: k6    !定义变量
    real*8 dPTao(2:4),zxAv(2:4)
    integer i,k,jb,mb,j

    GYQDL(:,4) = 0.
    
    j = 0

    !读取表面压力和剪切力分布
    do k = 1,BJZS_WM    !循环所有物面
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            j = j + 1
            dPTao(2:4) = PTAO(2:4,j)  !压力矢量与剪切力矢量和

            if(k /= BJFB_FSI(k6)) cycle

            do i = 1,ZXZS    !计算每个振型
                zxAv(:) = 0.
                do jb = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
                    zxAv(:) = zxAv(:)+JGZX_CFD(3*i-2 : 3*i, WGSYJD_BJ(jb))
                enddo
                zxAv(:) = zxAv(:)/(WGSYJDXH_BJ(mb)-WGSYJDXH_BJ(mb-1))    !取平均值

                GYQDL(i,4) = GYQDL(i,4)+(zxAv(:) .sldj. dPTao(:))
            enddo    !计算每个振型
        enddo
    enddo    !循环所有物面

    GYQDL(:,4) = GYQDL(:,4)*LLDY
end subroutine GeneralForce
