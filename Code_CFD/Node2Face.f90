
!由节点参数插值出面心值
!计算面心处的网格速度
subroutine Vgrdf_Node(nf,VgrdF)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 VgrdF(2:4)
    integer kj,nd


    VgrdF(:) = 0.
    do nd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        do kj = 2,4
            VgrdF(kj) = VgrdF(kj)+VGRDNOD(kj,MSYJD(nd)) !求和
        enddo
    enddo
    nd = MSYJDXH(nf)-MSYJDXH(nf-1)
    VgrdF(:) = VgrdF(:)/nd   !面节点网格运动速度算术平均
end subroutine Vgrdf_Node



!计算面心处流场值
!输入每个网格m各个面的编号nf，通过该面nf上所有节点流场参数算术平均来计算交界面面心的流场参数
!返回值为该面nf面心的原始变量流场参数Qf
subroutine Qf_Node(nf,Qf)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 Qf(5)
    integer kj,nd


    Qf(:) = 0.
    do nd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        do kj = 1,5
            Qf(kj) = Qf(kj)+YSBL_JD(kj,MSYJD(nd)) !此处用重构的节点上原始变量的值进行加和
        enddo
    enddo

    nd = MSYJDXH(nf)-MSYJDXH(nf-1)
    Qf(:) = Qf(:)/nd          !取算术平均
end subroutine Qf_Node