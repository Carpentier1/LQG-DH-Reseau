function [costSim,ectSim,listx,listu,listv,listw,trajc, ...
          listFU,listFu,listFV,listFv]= ...
                 Simulation_ar1_MC(Nsim,Ninc,Bquad,Bline,Bcons, ...
                                   T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT, ...
                                   classe,lambdaini,xi,Xi,Om)

// -------------------------------------------------------------------
// Simulation de Monte Carlo sur le probleme  obtenu apres elimination
// des controles h (production HD) et phi (flux aux noeuds du reseau),
// avec des multiplicateurs suivant un processus AR(1) stationnaire.
//
// On dispose en entree de fonctions de Bellman sur l'etat augmente du
// probleme (x,lambda)
//
// On retourne en sortie les parametres des feedbacks sur u et v, afin
// de pouvoir faire ensuite une simulation de type Bellman.
// -------------------------------------------------------------------

// Initialisation des trajectoires
listu = list();
listv = list();
listw = list();
listx = list();
trajc = zeros(Nsim,T+1);
// Initialisation des feedbacks
listFU = list();
listFu = list();
listFV = list();
listFv = list();
// Etats initiaux et etat augmente
xaug = diag([xini;lambdaini]) * ones(nx+nn,Nsim);
x = xaug(1:nx,:);
lambda = xaug(nx+1:nx+nn,:);
xbis = diag(xini) * ones(nx,Nsim);
lambdabis = diag(lambdaini) * ones(nn,Nsim);
//
listx($+1) = x;
// Boucle sur les pas de temps
t = 0;
for d=1:D
    icl = Acl(d);
    Data = classe(icl);
    [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
     At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
    for h=1:TD(d)
        t = t + 1;
        // - bruit
        w = grand(Nsim,"mn",Moy,Sig);
        // - fonction de Bellman en fin de pas de temps
        Pnew = Bquad(t+1);
        pnew = Bline(t+1);
        rnew = Bcons(t+1);
        // - cout instantane et dynamique avec etat augmente
        Mfrak = [ Mt zeros(nx,nn) ; zeros(nn,nx) zeros(nn,nn) ];
        Nfrak = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
        mfrak = [ mt(:,h) ; zeros(nn,1) ];
        nfrak = [ nt(:,h) ; qt(:,h) ];
        Afrak = [ At zeros(nx,nn) ; zeros(nn,nx) Xi ];
        Bfrak = [ Bt Ct ; zeros(nn,nu+nv) ];
        Wfrak = [ Wt ; Om ];
        cfrak = [ ct(:,h) ; xi(:,t) ];
        // - calcul des parametres des feedbacks en u et v
        E = Bfrak' * Pnew  *Afrak;
        F = Nfrak + (Bfrak'*Pnew*Bfrak); 
        invF = inv(F);
        f = nfrak + (Bfrak'*pnew) + (Bfrak'*Pnew*cfrak);
        Gnew = - (invF*E);
        gnew = - (invF*f);
        Unew = Gnew(1:nu,:);
        unew = gnew(1:nu);
        Vnew = Gnew(nu+1:nu+nv,:);
        vnew = gnew(nu+1:nu+nv);
        // - controles a appliquer
        u = (Unew*xaug) + (diag(unew)*ones(nu,Nsim));
        v = (Vnew*xaug) + (diag(vnew)*ones(nv,Nsim));
        // - etat suivant
        xaugnew = (Afrak*xaug) + (Bfrak*[u;v]) + (Wfrak*w) + ...
               (diag(cfrak)*ones(nx+nn,Nsim));
        xnew = xaugnew(1:nx,:);
        lambdanew = xaugnew(nx+1:nx+nn,:);
        // - cout instantane
        trajc(:,t) = sum(0.5*(xaug.*(Mfrak*xaug)),1) + ...
                     sum(0.5*(u.*(Nt*u)),1) + ...
                     sum(0.5*(v.*(Qt*v)),1) + ...
                     (mt(:,h)'*x) + (nt(:,h)'*u) + ...
                     (qt(:,h)'*v) + (zt(:,h)'*w) + dt(:,h);
        // - trajectoires
        listu($+1) = u;
        listv($+1) = v;
        listw($+1) = w;
        listx($+1) = xnew;
        // - feedbacks
        listFU($+1) = Unew;
        listFu($+1) = unew;
        listFV($+1) = Vnew;
        listFv($+1) = vnew;
        // - mise a jour de l'etat
        xaug = xaugnew;
        x = xnew;
        lambda = lambdanew;
    end
end
// Cout final
trajc(:,T+1) = sum(0.5*(x.*(MT*x)),1) + (mT'*x) + dT;
// Cout moyen empirique de la simulation
costSim = sum(trajc) / Nsim;
// Ecart-type empirique de la simulation
costdif = zeros(Nsim,1);
for s=1:Nsim
    costdif(s) = sum(trajc(s,:),2) - costSim;
end
ectSim = sqrt(sum(costdif.*costdif)/(Nsim-1));

endfunction
