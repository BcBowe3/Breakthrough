/* 80 simulated people with the variable names overlap_twoarm.sas uses. */
data cohort;
  length group $16 sex $1 race $1 smoke $1;
  call streaminit(11);
  do id = 1 to 80;
    group = ifc(mod(id,2)=0, "BREAK", "REF");
    sex   = ifc(rand("uniform") < 0.5, "M", "F");
    race  = substr("WBO", ceil(3*rand("uniform")), 1);
    smoke = ifc(rand("uniform") < 0.4, "Y", "N");
    age   = 30 + floor(55*rand("uniform"));
    t0    = 22000 + floor(30*rand("uniform"));
    endoffollow = t0 + 250 + floor(150*rand("uniform"));
    if rand("uniform") < 0.3 then outcome = t0 + 40 + floor(200*rand("uniform"));
    output;
  end;
run;

%macro count(label, ds);
  proc sql noprint;
    select count(*) into :n from &ds where not missing(ps_outcome) and not missing(time);
  quit;
  %put &label: &n people reach the Cox model;
%mend;

/* As written: output keeps no t0, and ps_outcome is set from a variable named ps. */
proc logistic data=cohort noprint;
  class sex race smoke;
  model group(event="BREAK") = age;
  output out=ps (keep=id group ps_score endoffollow outcome) pred=ps_score;
run;
data psw;
  set ps;
  if group="REF" then ps_outcome=ps;
  if group="BREAK" then ps_outcome=(1-ps);
  drop ps;
run;
data cohort2; set cohort(keep=id t0); run;
data asis;
  merge psw cohort2; by id;
  if outcome ^=. and outcome<=endoffollow then do; event=1; time=outcome-t0; end;
  else do; event=0; time=endoffollow-(t0+30); end;
run;
%count(As written, asis)

/* With t0 kept and ps_score used. */
proc logistic data=cohort noprint;
  class sex race smoke;
  model group(event="BREAK") = age;
  output out=ps2 (keep=id group ps_score endoffollow t0 outcome) pred=ps_score;
run;
data psw2;
  set ps2;
  if group="REF" then ps_outcome=ps_score;
  if group="BREAK" then ps_outcome=(1-ps_score);
  drop ps_score;
run;
data fixed;
  set psw2 (where=(ps_outcome^=.));
  if outcome ^=. and outcome<=endoffollow then do; event=1; time=outcome-t0; end;
  else do; event=0; time=endoffollow-(t0+30); end;
run;
%count(With the fix, fixed)
