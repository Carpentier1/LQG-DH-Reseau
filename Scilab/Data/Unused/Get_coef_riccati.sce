function [alpha,betaa,delta,zeta,Ahat,Bhat,What,chat, ...
                Gamm,gamm,alphadot,deltadot,zetadot, ...
                alphahat,deltahat,zetahat]=Get_coef_riccati(Coef);

    // -----------------------------------------------------
    // Acquisition des coefficients calcules par Riccati DHD
    // -----------------------------------------------------

    alpha      = Coef(1);
    betaa      = Coef(2);
    delta      = Coef(3);
    zeta       = Coef(4);
    Ahat       = Coef(5);
    Bhat       = Coef(6);
    What       = Coef(7);
    chat       = Coef(8);
    Gamm       = Coef(9);
    gamm       = Coef(10);
    alphadot   = Coef(11);
    deltadot   = Coef(12);
    zetadot    = Coef(13);
    alphahat   = Coef(14);
    deltahat   = Coef(15);
    zetahat    = Coef(16);

endfunction
