    !一代新人换旧人
    subroutine UnsteadyValueUpdate()
    use MODULE_CFD
    implicit none
    integer i,m

    if(allocated(ZB_JD1)) then
        ZB_JD2(:,:) = ZB_JD1(:,:)
        ZB_JD1(:,:) = ZB_JD(:,:)
    endif
    
    if(allocated(WGTJ1)) then
        WGTJ2(:) = WGTJ1(:)
        WGTJ1(:) = WGTJ(:)
    endif
    
    !NS
    if(allocated(YSBL1)) then
        YSBL2(:,:) = YSBL1(:,:)
        YSBL1(:,:) = YSBL(:,:)
    endif
    
    !SA
    if(allocated(VC1)) then
        VC2(:) = VC1(:)
        VC1(:) = VC(:)
    endif
    
    !SST
    if(allocated(KWT1)) then
        KWT2(:,:) = KWT1(:,:)
        KWT1(:,:) = KWT(:,:)
    endif
    
    !Gamma
    if(allocated(GAMMAT1)) then
        GAMMAT2(:) = GAMMAT1(:)
        GAMMAT1(:) = GAMMAT(:)
    endif
    
    !ReTheta
    if(allocated(RETHETA21)) then
        RETHETA22(:) = RETHETA21(:)
        RETHETA21(:) = RETHETA2(:)
    endif
    
    !ZB_JD1(:,:),YSBL1(:,:),VC1(:),KWT1(:,:),GAMMAT1(:),RETHETA21(:),WGTJ1(:)
    !ZB_JD2(:,:),YSBL2(:,:),VC2(:),KWT2(:,:),GAMMAT2(:),RETHETA22(:),WGTJ2(:)
    end subroutine