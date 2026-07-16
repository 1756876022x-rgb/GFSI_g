

!gamma-Theta Transition Model, Coupled with KW Model.
subroutine TransitionMain()
    use MODULE_CFD
    implicit none

    call ReThetaSolver()    !先求解动量厚度雷诺数的输运方程
    call GammaSolver()      !再求解间歇因子的输运方程
end subroutine TransitionMain
