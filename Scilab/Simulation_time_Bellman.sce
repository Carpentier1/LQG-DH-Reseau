function [costSimBel]=Simulation_time_Bellman(listFU,listFu,listFV,listFv, ...
                                 T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe)

// --------------------------------------------------------------------
// Simulation de Bellman sur le probleme  obtenu apres  elimination des
// controles h (production  HD) et phi (flux aux noeuds du reseau), qui
// fournit une borne superieure exacte du cout optimal du probleme.
//
// On dispose en entree des feedbacks sur u (production DH) et v (debit
// des arcs) qui sont effectivement appliqués au probleme
// 
// --------------------------------------------------------------------

// Initialisation des fonctions de Bellman
Bqua = list();
Blin = list();
Bcon = list();
for t=1:T+1
    Bqua(t) = 0;
    Blin(t) = 0;
    Bcon(t) = 0;
end
// Fonction de Bellman a l'instant final
P = MT;
p = mT;
r = dT;
Bqua(T+1) = P;
Blin(T+1) = p;
Bcon(T+1) = r;
// Recursion de Riccatti
for d=D:-1:1
    // - donnees propres au bloc temporel
    icl = Acl(d);
    Data = classe(icl);
    [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
     At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
    // - recursion temporelle
    for h=TD(d):-1:1
        t = TDi(d) + h - 1;
        // . coefficients des controles
        Gamu = listFU(t);
        gamu = listFu(t);
        Gamv = listFV(t);
        gamv = listFv(t);
        // . modification du cout et de la dynamique
        Mtb = Mt + (Gamu'*Nt*Gamu) + (Gamv'*Qt*Gamv)
        mtb = mt(:,h) + (Gamu'*Nt*gamu) + (Gamv'*Qt*gamv) + ...
              (Gamu'*nt(:,h)) + (Gamv'*qt(:,h));
        dtb = dt(:,h) + (0.5*gamu'*Nt*gamu) + (0.5*gamv'*Qt*gamv) + ...
              (gamu'*nt(:,h)) + (gamv'*qt(:,h));
        Atb = At + (Bt*Gamu) + (Ct*Gamv);
        ctb = ct(:,h) + (Bt*gamu) + (Ct*gamv);
        // . calcul de Riccati
        Pnew = Mtb + (Atb'*P*Atb);
        pnew = mtb + (Atb'*(p+(P*ctb)));
        rnew = dtb + (0.5*ctb'*P*ctb) + (0.5*trace(Sig*Wt'*P*Wt)) + ...
               (p'*ctb) + r;
        // . stockage des fonctions de Bellman et des feedbacks
        Bqua(t) = Pnew;
        Blin(t) = pnew;
        Bcon(t) = rnew;
        // . mise a jour pour le pas de temps precedent
        P = Pnew;
        p = pnew;
        r = rnew;
    end
end

// Borne superieure exacte
costSimBel = (0.5*xini'*P*xini) + (p'*xini) + r;

endfunction
