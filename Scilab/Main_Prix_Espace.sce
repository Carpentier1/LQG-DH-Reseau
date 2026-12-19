// ===================================================================
// Solution du probleme global LQG reseau en DH par decomposition prix
// ===================================================================

// On resoud le probleme global en dualisant la contrainte
// reseau avec un multiplicateur deterministe, en  mettant
// en oeuvre un algorithme de type Uzawa.  On utilise donc
// la formulation du probleme dans  laquelle les variables
// h (production HD) ont ete eliminees. On notera que l'on
// n'a pas utilise la decomposition  naturelle du probleme
// induite par la dualisation de la contrainte reseau

clear;

// ------------------
// Donnees generales
// -----------------

// Numero de fenetre graphique
numwin = 0;
// Mode accelere pour la simulation et l'affichage
//  -1 :    1000 scenarios de Monte carlo et pas de visualisation
//   0 :   10000 scenarios de Monte carlo
//   1 :  100000 scenarios de Monte carlo
//   2 : 1000000 scenarios de Monte carlo
modfast = 2;
// Generateur aleatoire
grand("setsd",123456789);
// Fonctions utiles
exec('Data/Get_data_global_o.sce');
exec('Data/Get_data_global_c.sce');
exec('Data/Get_data_global.sce');
exec('Data/Get_data_classe_o.sce');
exec('Data/Get_data_classe_c.sce');
exec('Data/Get_data_classe.sce');
exec('Riccatti_gene.sce');
exec('Simulation_time_MC.sce');
exec('Simulation_time_Bellman.sce');
exec('Visualisation.sce');

// -------------------------------------
// Donnees du probleme global LQG reseau
// -------------------------------------

// Parametres modificatifs des donnees
exec('Parametres.sce');
// Donnees du probleme original et elimination
// - donnees du probleme original
exec('Data/Data_probleme_o.sce');
// - donnees du probleme apres elimination de h
exec('Data/Data_probleme_c.sce');

// -------------------------------------------
// Parametres de l'algorithme de gradient dual
// -------------------------------------------

// Tolerance de convergence
tol = 0.00001;
// Nombre d'iterations
Niter = 1000;
// Longueur du pas
pasrho = 0.0050;
// Multiplicateur initial
lambda = 2.0 * ones(nn,T);

// -------------------------------------------
// Iterations de l'algorithme de gradient dual
// -------------------------------------------

for iter=1:Niter
    // Initialisation du probleme reseau
    vstar = zeros(na,T);
    cstar = zeros(1,T);
    // Initialisation du probleme aux noeuds
    // - fonctions de Bellman et des feedbacks
    Bquad = list();
    Bline = list();
    Bcons = list();
    Feedu = list();
    feedu = list();
    Feedphi = list();
    feedphi = list();
    for t=1:T+1
        Bquad(t) = 0;
        Bline(t) = 0;
        Bcons(t) = 0;
    end
    for t=1:T
        Feedu(t) = 0;
        feedu(t) = 0;
        Feedphi(t) = 0;
        feedphi(t) = 0;
    end
    // - gradients
    alphabar = list();
    betaabar = list();
    for t=1:T
        alphabar($+1) = zeros(nn,nx);
        betaabar($+1) = zeros(nn,1);
    end
    // - fonction de Bellman a l'instant final
    P = MT;
    p = mT;
    r = dT;
    Bquad(T+1) = P;
    Bline(T+1) = p;
    Bcons(T+1) = r;
    // Recursion temporelle sur les blocs
    for d=D:-1:1
        // - donnees propres au bloc
        icl = Acl(d);
        Data = classe_c(icl);
        [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
         Atc,Btc,Ctc,Wtc,ctc,Moy,Sig] = Get_data_classe_c(Data);
        // - recursion temporelle sur les pas de temps du bloc
        for h=TD(d):-1:1
            t = TDi(d) + h - 1;
            // - resolution du probleme reseau
            vstar(:,t) = inv(Qtc) * Z' * lambda(:,t);
            cstar(t) = (0.5*vstar(:,t)'*Qtc*vstar(:,t)) -  ...
                       (lambda(:,t)'*Z*vstar(:,t));
            // - resolution du probleme aux noeuds
            // . prise en compte du terme de dualite
            qtm = qtc(:,h) + lambda(:,t);
            // . mise des donnees sous forme standard
            Nbar = [ Ntc zeros(nu,nphi) ; zeros(nphi,nu) Rtc ];
            Sbar = zeros(nx,nu+nphi);
            nbar = [ ntc(:,h) ; qtm ];
            Bbar = [ Btc Ctc ];
            // . calcul de Riccatti sur un pas de temps
            [Pnew,pnew,rnew,Gnew,gnew]= ...
                  Riccatti_gene(Mtc,Nbar,Sbar, ...
                                mtc(:,h),nbar,ztc(:,h),dtc(:,h), ...
                                Atc,Bbar,Wtc,ctc(:,h),Sig,P,p,r);
            // . formattage des resultats
            Unew = Gnew(1:nu,:);
            unew = gnew(1:nu);
            Phinew = Gnew(nu+1:nu+nphi,:);
            phinew = gnew(nu+1:nu+nphi);
            // . stockage des fonctions de Bellman et des feedbacks
            Bquad(t) = Pnew;
            Bline(t) = pnew;
            Bcons(t) = rnew;
            Feedu(t) = Unew;
            feedu(t) = unew;
            Feedphi(t) = Phinew;
            feedphi(t) = phinew;
            // . coefficients des gradients
            for tau=1:T
                if tau==t then
                    betaabar(tau) = phinew;
                    alphabar(tau) = Phinew;
                else
                    betaabar(tau) = betaabar(tau) + (alphabar(tau)* ...
                                    ((Btc*unew)+(Ctc*phinew)+ctc(:,h)));
                    alphabar(tau) = alphabar(tau) * ...
                                    (Atc+(Btc*Unew)+(Ctc*Phinew));
                end
            end
            // - mise a jour pour le pas de temps suivant
            P = Pnew;
            p = pnew;
            r = rnew;
        end
    end
    // Cout du probleme aux noeuds
    costBel = (0.5*xini'*P*xini) + (p'*xini) + r;
    // Cout du probleme reseau
    costRes = sum(cstar);
    // Cout du probleme dual
    costDua = costBel + costRes;
    // Calcul des gradients
    grad = zeros(nn,T)
    for tau=1:T
        grad(:,tau) = (alphabar(tau)*xini) + betaabar(tau) ...
                      - (Z*vstar(:,tau));
    end
    // Affichage de l'iteration
    printf('\n Iteration %i - Cout dual: %f - Gradient: %f', ...
           iter,costDua,norm(grad));
    // Test d'arret
    if norm(grad)<=tol then
        Niterf = iter;
        printf(' Convergence !\n');
        break;
    end
    // Mise a jour du multiplicateur
    lambda = lambda + (pasrho*grad);
end
printf('\nBellman lower bound   : %.3f\n',costDua);
// Sauvegarde des multiplicateurs optimaux
save('Res/Prix-Lambda.res',"lambda");

// -----------------
// Simulation finale
// -----------------

// Alors que la resolution du probleme a ete faite a l'aide
// de la formulation apres  elimination de h, la simulation
// se fait sur la formulation apres elimination de h et phi
//
exec('Data/Data_probleme.sce');

// Simulation de type Monte Carlo
//
// On effectue la simulation a l'aide des resultats  obtenus
// lors de la recursion de Riccatti : on enchaine les pas de
// temps  le long de scenarios de bruit, en  propageant d'un
// pas de temps a l'autre l'etat du systeme. Le calcul de la
// commande  optimale se fait en minimisant la somme du cout
// instantane  et du cout futur  donne par Bellman du pas de
// temps  suivant (typsim = 1). Dans ce probleme par dualite
// il n'est pas  possible d'utiliser les feedbacks  optimaux
// calcules  lors de l'algorithme  de Uzawa (typsim = 0) car
// ce sont les controles (u,phi) et non les controles (u,v).

// - type de la simulation
typsim = 1;
// - parametres de Monte Carlo et affichage
if modfast==2 then
    Nsim = 1000001;
    Ninc = 100000;
    viewsim = 1;
elseif modfast==1 then
    Nsim = 100001;
    Ninc = 10000;
    viewsim = 1;
elseif modfast==0 then
    Nsim = 10001;
    Ninc = 1000;
    viewsim = 1;
else
    Nsim = 1001;
    Ninc = 100;
    viewsim = 0;
end
// - simulation proprement dite
[costSim,ectSim,listx,listu,listv,listw,trajc, ...
 listFU,listFu,listFV,listFv] = ...
         Simulation_time_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                            Feedu,feedu,Feedphi,feedphi, ...
                            T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);

// - affichage de l'intervalle de confiance 95% du cout
p95Sim = 1.96 *(ectSim/(sqrt(Nsim)));
printf('Monte Carlo simulation: %.3f +/- %.3f\n',costSim,p95Sim);

// Trajectoires des variables du probleme original
// - vecteur des moyennes des bruits
ctt = [];
for d=1:D
    icl = Acl(d);
    Data = classe_o(icl);
    [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
     ctd,Moyd,Sigd,cte,Moye,Sige] = Get_data_classe_o(Data);
    ctt = [ ctt ; ctd' cte' ];
end
// - trajectoires des flux aux noeuds phi
listphi = list();
for t=1:T
    vt = listv(t);
    phit = Z *vt;
    listphi(t) = phit;
end
// - trajectoires des commandes HD h
listh = list();
for t=1:T
    ut = listu(t);
    wt = listw(t)
    wte = wt(nx+1:nx+nc,:)
    phit = listphi(t);
    cte = ctt(t,nx+1:nx+nc);
    listh(t) = diag(cte)*ones(nc,Nsim) + wte - phit -(Y*ut) ;
end

// Visualisation
[numwin] = Visualisation(numwin,viewsim,Nsim,Ninc,T, ...
                         listx,listu,listh,listphi,listv, ...
                         listw,trajc,ctt);

// Simulation de type Bellman
//
// Les matrices et les vecteurs  definissant les feedbacks u et phi
// (listFU, listFu, listFV, listFv) sont calcules par la simulation
// de type Monte Carlo, independamment du nombre de trajectoires du
// bruit utilise par la methode de Monte Carlo
[costSimBel]=Simulation_time_Bellman(listFU,listFu,listFV,listFv, ...
                                     T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);
// - affichage du cout
printf('Bellman simulation    : %.3f\n',costSimBel);

// ----------------------
// Stockage des resultats
// ----------------------

// Parametres modificatifs du probleme
bruitprix = grandbruit;
finalprix = grandfin;
netwkprix = grandres;
paramprix = [ bruitprix ; finalprix ; netwkprix ];
// Type du bruit
modprix = modfast;
// Couts
costprix = [ costDua ; costSimBel ; ...
             costSim ; costSim-p95Sim ; costSim+p95Sim ];
// Fonctions de Bellman
Bquadprix = Bquad;
Blineprix = Bline;
Bconsprix = Bcons;
// Feedbacks
Feeduprix = Feedu;
feeduprix = feedu;
Feedphiprix = Feedphi;
feedphiprix = feedphi;
save('Res/Prix.res',"paramprix","modprix","costprix", ...
                    "Bquadprix","Blineprix","Bconsprix", ...
                    "Feeduprix","feeduprix","Feedphiprix","feedphiprix");

// ---------------------------------------
// Comparaisons avec la resolution globale
// ---------------------------------------

if isfile('Res/Global.res') then
    // Resultats de la resolution globale
    load('Res/Global.res');
    bruitglob = paramglob(1);
    if bruitglob==bruitprix then
        // Ecart entre resolution globale et decomposition
        //
        // La theorie prevoit que la borne inferieure fournie
        // par la recursion de Bellman et le cout  optimal du
        // differe d'une quantite que l'on sait  calculer. On
        // ici ce calcul.
        Gap = 0.0; 
        for d=1:D
        // - donnees propres au bloc temporel
        icl = Acl(d);
        Data = classe(icl);
        [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
         At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
            for h=1:TD(d)
                t = TDi(d) + h - 1;
                Gap = Gap + ...
                      (0.5*trace(Sig*Wt'*(Bquadprix(t+1)-Bquadglob(t+1))*Wt));
            end
        end
        // Ecart relatif avec le cout optimal du probleme
        //
        // Ce ratio represente le pourcentage d'incertitude
        // non explique par la methode de decomposition.
        costDet = costglob(1);
        costOpt = costglob(2);
        ratio = (costDua-costOpt) / (costOpt-costDet);
        printf('\n Gap on the Bellman values');
        printf('\n - Bellman lower bound: %.3f',costDua);
        printf('\n - Optimal cost       : %.3f',costOpt);
        printf('\n - Observed gap       : %.3f',costDua-costOpt);
        printf('\n - Theoretical gap    : %.3f',Gap);
        printf('\n - Relative ratio (%%) : %.2f\n',ratio*100);
    else
        disp('Noise incompatibility with global resolution');
    end
else
    disp('Global resolution results unavailable');
end

// ===========
// Fin du code
// ===========
