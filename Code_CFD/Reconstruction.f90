

!进行面上值的插值重构
subroutine Reconstruction()
    use MODULE_CFD
    implicit none

    XZQ(:,:) = 1
    if(WGTSZS > 1) call InnerBoundaryTreat()    !内部边界插值
    call RECONSTRNODPARA(0)                     !将格心值插值到节点
    call CalGradient_Cell()                     !求解格心处的梯度QTIDU,TTIDU
    if(XZQLX > 0) call SlopeLimiter()           !限制器
    XZQ(:,:) = XZQ(:,:)*YFPZCGJD
end subroutine Reconstruction
