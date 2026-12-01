function [costSim,ectSim,listx,listu,listv,listw,trajc, ...
          listFU,listFu,listFV,listFv]= ...
                 Simulation_bloc_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                                    T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe)

// ---------------------------------------------------------
// Simulation du probleme LQG reseau en DH par bloc temporel
// ---------------------------------------------------------

// La simulation est faite en enchainant les blocs temporels
// de l'horizon d'optimisation. Pour chaque bloc, on calcule
// par Riccatti la solution du probleme de minimisation sur
// un bloc en minimisant la somme des couts instantanes du
// bloc et du cout final de Bellman du bloc.

// Initialisation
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
// Boucle sur les temps
t = 0;
for d=1:D
    icl = Acl(d);
    // Donnees de la classe de periodicite
    Data = classe(icl);
    [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
     At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
    // Optimisation du bloc par Riccatti
    // - initialisation
    Bquadbloc = list();
    Blinebloc = list();
    Bconsbloc = list();
    Feedubloc = list();
    feedubloc = list();
    Feedvbloc = list();
    feedvbloc = list();
    for h=1:TD(d)+1
        Bquadbloc(h) = 0;
        Blinebloc(h) = 0;
        Bconsbloc(h) = 0;
    end
    for h=1:TD(d)
        Feedubloc(h) = 0;
        feedubloc(h) = 0;
        Feedvbloc(h) = 0;
        feedvbloc(h) = 0;
    end
    // - fonction de Bellman en fin de bloc
    P = Bquad(d+1);
    p = Bline(d+1);
    r = Bcons(d+1);
    Bquadbloc(TD(d)+1) = P;
    Blinebloc(TD(d)+1) = p;
    Bconsbloc(TD(d)+1) = r;
    // - recursion de Riccatti
    for h=TD(d):-1:1
        // . mise des donnees sous forme standard Riccati
        Ncheck = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
        Scheck = zeros(nx,nu+nv);
        ncheck = [ nt ; qt ];
        Bcheck = [ Bt Ct ];
        // . calcul de Riccatti sur un pas de temps
        [Pnew,pnew,rnew,Gnew,gnew]= ...
        Riccatti_gene(Mt,Ncheck,Scheck, ...
                      mt(:,h),ncheck(:,h),zt(:,h),dt(:,h), ...
                      At,Bcheck,Wt,ct(:,h),Sig,P,p,r)
        // . formattage des resultats du feedback
        Unew = Gnew(1:nu,:);
        unew = gnew(1:nu);
        Vnew = Gnew(nu+1:nu+nv,:);
        vnew = gnew(nu+1:nu+nv);
        // . stockage des resultats
        Bquadbloc(h) = Pnew;
        Blinebloc(h) = pnew;
        Bconsbloc(h) = rnew;
        Feedubloc(h) = Unew;
        feedubloc(h) = unew;
        Feedvbloc(h) = Vnew;
        feedvbloc(h) = vnew;
        // . mise a jour pour le pas de temps a suivre
        P = Pnew;
        p = pnew;
        r = rnew;
    end
    // Simulation proprement dite du bloc
    for h=1:TD(d)
        t = t + 1;
        // - bruit
        w = grand(Nsim,"mn",Moy,Sig);
        // - calcul des commandes optimales
        if typsim==0 then
            // . en utilisant les feedbacks optimaux
            Unew = Feedubloc(h);
            unew = feedubloc(h);
            Vnew = Feedvbloc(h);
            vnew = feedvbloc(h);
            u = (Unew*x) + (diag(unew)*ones(nu,Nsim));
            v = (Vnew*x) + (diag(vnew)*ones(nv,Nsim));
        else
            //  - en utilisant les fonctions de Bellman
            Pnew = Bquadbloc(h+1);
            pnew = Blinebloc(h+1);
            rnew = Bconsbloc(h+1);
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
// Cout de la simulation
costSim = sum(trajc) / Nsim;
// Ecart-type empirique de la simulation
costdif = zeros(Nsim,1);
for s=1:Nsim
    costdif(s) = sum(trajc(s,:),2) - costSim;
end
ectSim = sqrt(sum(costdif.*costdif)/(Nsim-1));

endfunction
