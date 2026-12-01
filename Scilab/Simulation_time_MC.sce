function [costSim,ectSim,listx,listu,listv,listw,trajc, ...
          listFU,listFu,listFV,listFv]= ...
                 Simulation_time_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                                    Feedu,feedu,Feedv,feedv, ...
                                    T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe)

// -------------------------------------------------------------------
// Simulation de Monte Carlo sur le probleme  obtenu apres elimination
// des controles h (production HD) et phi (flux aux noeuds du reseau).
//
// On dispose en entree de feedbacks sur u (production DH) et v (debit
// des arcs du reseau) et de fonctions de Bellman sur l'etat x.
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
x = diag(xini) * ones(nx,Nsim);
listx($+1) = x;
// Initialisation des feedbacks
listFU = list();
listFu = list();
listFV = list();
listFv = list();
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
        // - calcul des commandes
        if typsim==0 then
            // . en utilisant l'expression de feedbacks optimaux
            Unew = Feedu(t);
            unew = feedu(t);
            Vnew = Feedv(t);
            vnew = feedv(t);
            u = (Unew*x) + (diag(unew)*ones(nu,Nsim));
            v = (Vnew*x) + (diag(vnew)*ones(nv,Nsim));
        else
            //  - en utilisant l'expression de fonctions de Bellman
            Pnew = Bquad(t+1);
            pnew = Bline(t+1);
            rnew = Bcons(t+1);
            Ncheck = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
            Scheck = zeros(nx,nu+nv);
            ncheck = [ nt ; qt ];
            Bcheck = [ Bt Ct ];
            E = Scheck' + (Bcheck'*Pnew*At);
            F = Ncheck + (Bcheck'*Pnew*Bcheck); 
            invF = inv(F);
            f = ncheck(:,h) + (Bcheck'*pnew) + (Bcheck'*Pnew*ct(:,h));
            Gnew = - (invF*E);
            gnew = - (invF*f);
            Unew = Gnew(1:nu,:);
            unew = gnew(1:nu);
            Vnew = Gnew(nu+1:nu+nv,:);
            vnew = gnew(nu+1:nu+nv);
            u = (Unew*x) + (diag(unew)*ones(nu,Nsim));
            v = (Vnew*x) + (diag(vnew)*ones(nv,Nsim));
        end
        // - etat suivant
        c = ct(:,h);
        xnew = (At*x) + (Bt*u) + (Ct*v) + (Wt*w) + ...
               (diag(c)*ones(nx,Nsim));
        // - cout instantane
        trajc(:,t) = sum(0.5*(x.*(Mt*x)),1) + ...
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
        x = xnew;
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
