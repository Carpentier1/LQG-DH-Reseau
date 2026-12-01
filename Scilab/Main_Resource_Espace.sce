// =======================================================================
// Solution du probleme global LQG reseau en DH par decomposition resource
// =======================================================================

// On resoud le probleme global en fixant les flots v dans
// les arcs a des valeurs deterministes puis en mettant en
// oeuvre un algorithme de type gradient sur ces flots.
// On utilise la formulation du probleme dans laquelle les
// variables h (production HD) ont  ete eliminees. On note
// que l'on n'a pas utilise la decomposition  naturelle du
// probleme lorsque les flots dans les arcs sont fixes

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
modfast = -1;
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

// --------------------------------------
// Parametres de l'algorithme de gradient
// --------------------------------------

// Tolerance de convergence
tol = 0.00001;
// Nombre d'iterations
Niter = 500;
// Longueur du pas
pasrho = 1.00;
// Flot initial des arcs
vtc = 0.0 * ones(na,T);

// --------------------------------------
// Iterations de l'algorithme de gradient
// --------------------------------------

for iter=1:Niter
    // Initialisation des fonctions de Bellman et des feedbacks
    Bquad = list();
    Bline = list();
    Bcons = list();
    Feedu = list();
    feedu = list();
    for t=1:T+1
        Bquad(t) = 0;
        Bline(t) = 0;
        Bcons(t) = 0;
    end
    for t=1:T
        Feedu(t) = 0;
        feedu(t) = 0;
    end
    // Initialisation des gradients a l'instant final
    alphatilde = list();
    betaatilde = list();
    for t=1:T
        alphatilde($+1) = zeros(na,nx);
        betaatilde($+1) = zeros(na,1);
    end
    // Fonction de Bellman a l'instant final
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
            // . mise des donnees sous forme standard
            Stilde = zeros(nx,nu);
            dtilde = (0.5*vtc(:,t)'*Qtc*vtc(:,t)) + ...
                     (0.5*vtc(:,t)'*Z'*Rtc*Z*vtc(:,t)) + ...
                     (qtc(:,h)'*Z*vtc(:,t)) + dtc(:,h);
            ctilde = ctc(:,h) + (Ctc*Z*vtc(:,t));
            // . calcul de Riccatti sur un pas de temps
            [Pnew,pnew,rnew,Unew,unew]= ...
            Riccatti_gene(Mtc,Ntc,Stilde, ...
                        mtc(:,h),ntc(:,h),ztc(:,h),dtilde, ...
                        Atc,Btc,Wtc,ctilde,Sig,P,p,r);
            // . stockage des fonctions de Bellman et des feedbacks
            Bquad(t) = Pnew;
            Bline(t) = pnew;
            Bcons(t) = rnew;
            Feedu(t) = Unew;
            feedu(t) = unew;
            // . coefficients des gradients
            for tau=1:T
                if tau==t then
                    betaatilde(tau) = ((Qtc+(Z'*Rtc*Z))*vtc(:,t)) + ...
                                      (Z'*qtc(:,h)) + (Z'*Ctc'*p) + ...
                                      (Z'*Ctc'*P*((Btc*unew)+ ...
                                       (Ctc*Z*vtc(:,t))+ctc(:,h)));
                    alphatilde(tau) = Z'*Ctc'*P*(Atc+(Btc*Unew));
                else
                    betaatilde(tau) = betaatilde(tau) + ...
                                      (alphatilde(tau)*((Btc*unew)+ ...
                                       (Ctc*Z*vtc(:,t))+ctc(:,h)));
                    alphatilde(tau) = alphatilde(tau) * (Atc+(Btc*Unew));
                end
            end
            // - mise a jour pour le pas de temps suivant
            P = Pnew;
            p = pnew;
            r = rnew;
        end
    end
    // Cout de Bellman a l'instant initial
    costBel = (0.5*xini'*P*xini) + (p'*xini) + r;
    // Calcul des gradients
    grad = zeros(na,T)
    for tau=1:T
        grad(:,tau) = (alphatilde(tau)*xini) + betaatilde(tau);
    end
    // Affichage de l'iteration
    printf('\n Iteration %i - Cout: %f - Gradient: %f', ...
           iter,costBel,norm(grad));
    // Test d'arret
    if norm(grad)<=tol then
        Niterf = iter;
        printf(' -----> Convergence !');
        break;
    end
    // Mise a jour des flots dans les arcs
    vtc = vtc - (pasrho*grad);
end
printf('\nBellman upper bound   : %.3f\n',costBel);

// -----------------
// Simulation finale
// -----------------

// Alors que la resolution du probleme a ete faite a l'aide
// de la formulation apres  elimination de h, la simulation
// se fait sur la formulation apres elimination de h et phi
//
exec('Data/Data_probleme.sce');

// Simulation de type Monte carlo
//
// On effectue la simulation a l'aide des resultats  obtenus
// lors de la recursion de Riccatti : on enchaine les pas de
// temps  le long de scenarios de bruit, en  propageant d'un
// pas de temps a l'autre l'etat du systeme. Le calcul de la
// commande  optimale se fait en minimisant la somme du cout
// instantane  et du cout futur  donne par Bellman du pas de
// temps  suivant (typsim = 1). Dans cette methode, il n'est
// pas satisfaisant d'utiliser les feedbacks calcules durant
// l'algorithme de gradient (typsim = 0) car ils portent sur
// u et non sur (u,v).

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
// - initialisation des feedbacks v (non utilises)
Feedv = list();
feedv =list();
for t=1:T
    Feedv(t) = 0;
    feedv(t) = 0;
end
// - simulation proprement dite
[costSim,ectSim,listx,listu,listv,listw,trajc, ...
 listFU,listFu,listFV,listFv] = ...
         Simulation_time_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                            Feedu,feedu,Feedv,feedv, ...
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
bruitquan = grandbruit;
finalquan = grandfin;
netwkquan = grandres;
paramquan = [ bruitquan ; finalquan ; netwkquan ];
// Type du bruit
modquan = modfast;
// Couts
costquan = [ costBel ; costSimBel ; ...
             costSim ; costSim-p95Sim ; costSim+p95Sim ];
// Fonctions de Bellman
Bquadquan = Bquad;
Blinequan = Bline;
Bconsquan = Bcons;
// Feedbacks
Feeduquan = Feedu;
feeduquan = feedu;
save('Res/Resource.res',"paramquan","modquan","costquan", ...
                        "Bquadquan","Blinequan","Bconsquan", ...
                        "Feeduquan","feeduquan");

// ---------------------------------------
// Comparaisons avec la resolution globale
// ---------------------------------------

if isfile('Res/Global.res') then
    // Resultats de la resolution globale
    load('Res/Global.res');
    bruitglob = paramglob(1);
    if bruitglob==bruitquan then
        // Ecart entre resolution globale et decomposition
        //
        // La theorie prevoit que la borne superieure fournie
        // par la recursion de Bellman et le cout  optimal du
        // differe d'une quantite que l'on sait  calculer. On
        // ici ce calcul.
        Gap = 0.0; 
        for d=1:D
            for h=1:TD(d)
                t = TDi(d) + h - 1;
                Gap = Gap + ...
                      (0.5*trace(Sig*Wt'*(Bquadquan(t+1)-Bquadglob(t+1))*Wt));
            end
        end
        // Ecart relatif avec le cout optimal du probleme
        //
        // Ce ratio represente le pourcentage d'incertitude
        // non explique par la methode de decomposition.
        costDet = costglob(1);
        costOpt = costglob(2);
        ratio = (costBel-costOpt) / (costOpt-costDet);
        printf('\n Gap on the Bellman values');
        printf('\n - Bellman upper bound: %.3f',costBel);
        printf('\n - Optimal cost       : %.3f',costOpt);
        printf('\n - Observed gap       : %.3f',costBel-costOpt);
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
