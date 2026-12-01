function [Param_intra]= Fonction_intraday(T,D,TD,Ncl,Acl,TC,TDi,TDf, ...
                                          nx,nu,nv,xini,MT,mT,dT,classe)

// ------------------------------------------
// Calcul des fonctions intraday par Riccatti
// ------------------------------------------

Param_intra = list();
// Boucle sur les classes de periodicite
for icl=1:Ncl
    // - fonctions de Bellman intraday
    Bquadint = list();
    for h=1:TC(icl)+1
        Bquadint(h) = 0;
    end
    // - donnees de la classe de periodicite
    Data = classe(icl);
    [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
     At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
    // - fonction de Bellman au temps final du bloc
    P = zeros(nx,nx);
    p = zeros(nx,1);
    r = 0.0;
    Bquadint(TC(icl)+1) = P;
    // - coefficients de p et r fonctions de nu au temps final
    theta   = eye(nx,nx);
    kappa   = zeros(nx,1);
    Ksi     = zeros(nx,nx);
    ksi     = zeros(nx,1);
    epsilon = 0.0;
    // - recursion de Riccatti sur le bloc
    for h=TC(icl):-1:1
        // . mise des donnees sous forme standard Riccati
        Ncheck = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
        Scheck = zeros(nx,nu+nv);
        ncheck = [ nt(:,h) ; qt(:,h) ];
        Bcheck = [ Bt Ct ];
        // . calcul de Riccatti
        [Pnew,pnew,rnew,Gnew,gnew,lbloc] = ...
              Riccatti_gene(Mt,Ncheck,Scheck, ...
                            mt(:,h),ncheck,zt(:,h),dt(:,h), ...
                            At,Bcheck,Wt,ct(:,h),Sig,P,p,r);
        // . formattage des resultats du feedback
        Unew = Gnew(1:nu,:);
        unew = gnew(1:nu);
        Vnew = Gnew(nu+1:nu+nv,:);
        vnew = gnew(nu+1:nu+nv);
        // . coefficients de p et r fonctions de nu
        fcheck = lbloc(1);
        gcheck = lbloc(2);
        hcheck = lbloc(3);
        E = lbloc(4);
        invF = lbloc(5);
        coef = (Bcheck'*kappa) + fcheck;
        thetanew = (At'-(E'*invF*Bcheck')) * theta;
        kappanew = ((At'-(E'*invF*Bcheck'))*kappa) + gcheck - (E'*invF*fcheck);
        Ksinew = Ksi - (theta'*Bcheck*invF*Bcheck'*theta);
        ksinew = ksi + (theta'*ct(:,h)) - (theta'*Bcheck*invF*coef);
        epsnew = epsilon + hcheck + (kappa'*ct(:,h)) - (0.5*coef'*invF*coef);
        // . stockage de la fonction intraday
        Bquadint(h) = Pnew;
        // . mise a jour pour le pas de temps a suivre
        P = Pnew;
        theta   = thetanew;
        kappa   = kappanew;
        Ksi     = Ksinew;
        ksi     = ksinew;
        epsilon = epsnew;
    end
    // - stockage des resultats de Riccati de la classe de periodicite
    Param_intra($+1) = list(P,theta,kappa,Ksi,ksi,epsilon,Bquadint);
end

endfunction
