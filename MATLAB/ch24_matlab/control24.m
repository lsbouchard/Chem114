% Simulated instrument. Drift level 0..4, actions wait or reset.
% Reward for wait: 1-.3*level. Reset consumes a cycle and costs .2.
rng(114,'twister')
g = .9; Q = zeros(5,2); count = Q; V = zeros(5,1);
reward = [1-.3*(0:4)' -.2*ones(5,1)];
next = [[2;3;4;5;5] ones(5,1)];
for j = 1:500
    V = max(reward+g*V(next),[],2);
end
for j = 1:40000
    s = randi(5); a = randi(2); count(s,a) = count(s,a)+1;
    eta = count(s,a)^(-.55);
    Q(s,a) = Q(s,a)+eta*(reward(s,a)+g*max(Q(next(s,a),:))-Q(s,a));
end
[~,policy] = max(Q,[],2);
disp([V Q policy]); assert(max(abs(V-max(Q,[],2)))<.001)
