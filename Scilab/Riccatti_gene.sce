function [Pnew,pnew,rnew,Gnew,gnew,lbloc]= ...
               Riccatti_gene(M,N,S,m,n,z,d, ...
                             A,B,W,c,Sig,P,p,r)

    // -------------------------------------------------------------
    // Recursion de Riccatti sur un pas de temps dans le cas general
    // (pas de contrainte lineaire non dynamique)
    //
    // La fonction de Bellman est de la forme
    //     0.5 x Pnew x  +  pnew x  +  rnew
    // et le feedback optimal est de la forme
    //     Unew x  +  unew
    //
    // La liste lbloc contient les parametres permettant le calcul
    // de la dependance en nu des elements de la fonction intraday
    // dans la decomposition par blocs
    // -------------------------------------------------------------

    // Matrices et vecteurs utiles pour la recursion
    E = S' + (B'*P*A);
    F = N + (B'*P*B);
    invF = inv(F);
    G = M + (A'*P*A);
    f = n + (B'*p) + (B'*P*c);
    g = m + (A'*p) + (A'*P*c);
    h = (0.5*trace(Sig*W'*P*W)) + (0.5*c'*P*c) + (p'*c) + d + r;
    // Recursion de Riccatti
    Pnew = G - (E'*invF*E);
    pnew = g - (E'*invF*f);
    rnew = h - (0.5*f'*invF*f);
    // Test et symetrisation de la matrice P
    deltaP = norm(Pnew-Pnew','fro');
    if deltaP>=1.0e-10 then
        printf(' *S*');
        Pnew = (Pnew+Pnew') / 2.0;
    end
    // Controle optimal
    Gnew = - (invF*E);
    gnew = - (invF*f);
    // Matrices et vecteurs utiles pour la decomposition par bloc
    fcheck = n + (B'*P*c);
    gcheck = m + (A'*P*c);
    hcheck = (0.5*trace(Sig*W'*P*W)) + (0.5*c'*P*c) + d;
    lbloc = list(fcheck,gcheck,hcheck,E,invF);

endfunction
