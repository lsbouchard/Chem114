y = [97 99 100 100 101 103 101.3 102.3 104.3 105.3 104 106 108]';
id = [ones(6,1);2*ones(4,1);3*ones(3,1)];
[pF,tbl,st] = anova1(y,id,'off');
disp(st.gnames)
disp([pF tbl{2,5} st.df st.s^2])
T = multcompare(st,'CriticalValueType','tukey-kramer', ...
    'Alpha',0.05,'Display','off');
D = multcompare(st,'CriticalValueType','dunnett', ...
    'ControlGroup',1,'Alpha',0.05,'Display','off');
disp(T), disp(D)
