Y = [4 5 8;5 6 9;6 7 10];
[pF,tbl,st] = anova1(Y,{'A','B','C'},'off');
disp(st.gnames)
disp([pF tbl{2,5} st.df st.s^2])
T = multcompare(st,'CriticalValueType','tukey-kramer', ...
    'Alpha',0.05,'Display','off');
D = multcompare(st,'CriticalValueType','dunnett', ...
    'ControlGroup',1,'Alpha',0.05,'Display','off');
disp(T), disp(D)

w = [-1;0.5;0.5];
L = mean(Y,1)*w;
se = st.s*sqrt(sum(w.^2)/size(Y,1));
ci = L+[-1 1]*tinv(0.975,st.df)*se;
disp([L se ci])
