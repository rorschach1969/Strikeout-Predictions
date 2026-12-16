/* Simulated pitching rows (n=90) with the variable names from finalProjectCode.sas.
   Compares the "Polynomial Forward w/ Centered Variables" model fitted on
   quadratic_forward (as written) and on quadratic_forward_center. */
data pitching;
call streaminit(2024);
do i = 1 to 90;
  IP = max(20, 107 + 45*rand('normal'));
  HR = max(0, round(12 + 5*rand('normal')));
  BB = max(1, round(0.32*IP + 6*rand('normal')));
  Balls = round(5.8*IP + 40*rand('normal'));
  Strikes = round(10.4*IP + 60*rand('normal'));
  K_9 = max(3, 8.1 + 1.6*rand('normal'));
  BB_9 = max(0.5, 3.0 + 0.9*rand('normal'));
  K_BB = max(0.8, 3.0 + 1.0*rand('normal'));
  SO = round(IP*K_9/9 + 4*rand('normal'));
  output;
end;
drop i;
run;

data center_values;
set pitching;
ipc = IP- 107.3424476;
hrc = HR-12.2832691;
bbc = BB-34.7642276;
ballsc = Balls-627.8836115;
strikesc = Strikes-1114.70;
k9c = K_9-8.1100000;
bb9c = BB_9-3.0244929;
kbbc = K_BB-2.9804664;
run;

data quadratic_forward;
set pitching;
hrbb = HR*BB;
hr_balls = HR*Balls;
ip_strikes = IP*Strikes;
balls_kbb = Balls*K_BB;
k9_kbb = K_9*K_BB;
strikes_k9 = Strikes*K_9;
k9ip = (K_9)*(IP);
bb_kbb = (BB)*(K_BB);
bb9_kbb = (BB_9)*(K_BB);
run;

data quadratic_forward_center;
set center_values;
hrbb = hrc*bbc;
hr_balls = hrc*ballsc;
ip_strikes = ipc*strikesc;
balls_kbb = ballsc*kbbc;
k9_kbb = k9c*kbbc;
strikes_k9 = strikesc*k9c;
k9ip = (k9c)*(ipc);
bb_kbb = (bbc)*(kbbc);
bb9_kbb = (bb9c)*(kbbc);
run;

title "As written: quadratic_forward (not centered)";
PROC REG data = quadratic_forward;
MODEL SO = IP hrbb hr_balls ip_strikes K_9 k9ip strikes_k9 bb_kbb balls_kbb k9_kbb bb9_kbb/ vif;
RUN;

title "With the fix: quadratic_forward_center";
PROC REG data = quadratic_forward_center;
MODEL SO = IP hrbb hr_balls ip_strikes K_9 k9ip strikes_k9 bb_kbb balls_kbb k9_kbb bb9_kbb/ vif;
RUN;
