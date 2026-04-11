function res = gen_period(f,Dur,RepTime,fd,i)
Td=1/fd;
SPD = floor(Dur*fd) % samplesize for duration
SPR = floor(RepTime*fd) % samplesize for repeat signal
t = -Td*SPD/2:Td:Td*SPD/2;

res = sin(2*pi*t*f); 
res(SPD:SPR)=0;
% stem(res);