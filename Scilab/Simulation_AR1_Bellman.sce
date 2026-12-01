function [costSimBel]=Simulation_ar1_Bellman(listFU,listFu,listFV,listFv, ...
                                 T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT, ...
                                 classe,lambdaini,xi,Xi,Om)

// -------------------------------------------------------------------
// Simulation de Bellman sur le probleme obtenu apres  elimination des
// controles h (production HD) et phi (flux aux noeuds du reseau). Les
// multiplicateurs suivent un processus AR(1) : on utilise donc l'etat
// augmente (x,lambda) pour le traitement du probleme.
//
// On dispose en entree des feedbacks sur u (production DH) et v (debit
// des arcs) qui ont ete calcules lors de la simulation de Monte Carlo,
// et qui sont effectivement appliqués au systeme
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
P = [ MT zeros(nx,nn) ; zeros(nn,nx) zeros(nn,nn) ];
p = [ mT ; zeros(nn,1) ];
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
        // . augmentation de l'etat et de la commande
        Mfrak = [ Mt zeros(nx,nn) ; zeros(nn,nx) zeros(nn,nn) ];
        Nfrak = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
        mfrak = [ mt(:,h) ; zeros(nn,1) ];
        nfrak = [ nt(:,h) ; qt(:,h) ];
        Afrak = [ At zeros(nx,nn) ; zeros(nn,nx) Xi ];
        Bfraku = [ Bt ; zeros(nn,nu) ];
        Bfrakv = [ Ct ; zeros(nn,nv) ];
        Bfrak = [ Bt Ct ; zeros(nn,nu+nv) ];
        Wfrak = [ Wt ; Om ];
        cfrak = [ ct(:,h) ; xi(:,t) ];
        // . parametres des controles
        Gamu = listFU(t)
        gamu = listFu(t)
        Gamv = listFV(t)
        gamv = listFv(t)
        // . modification du cout et de la dynamique
        Mtb = Mfrak + (Gamu'*Nt*Gamu) + (Gamv'*Qt*Gamv)
        mtb = mfrak + (Gamu'*Nt*gamu) + (Gamv'*Qt*gamv) + ...
              (Gamu'*nt(:,h)) + (Gamv'*qt(:,h));
        dtb = dt(:,h) + (0.5*gamu'*Nt*gamu) + (0.5*gamv'*Qt*gamv) + ...
              (gamu'*nt(:,h)) + (gamv'*qt(:,h));
        Atb = Afrak + (Bfraku*Gamu) + (Bfrakv*Gamv);
        ctb = cfrak + (Bfraku*gamu) + (Bfrakv*gamv);
        // . calcul de Riccati
        Pnew = Mtb + (Atb'*P*Atb);
        pnew = mtb + (Atb'*(p+(P*ctb)));
        rnew = dtb + (0.5*ctb'*P*ctb) + (0.5*trace(Sig*Wfrak'*P*Wfrak)) + ...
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
costSimBel = (0.5*[xini;lambdaini]'*P*[xini;lambdaini]) + ...
             (p'*[xini;lambdaini]) + r;

endfunction
