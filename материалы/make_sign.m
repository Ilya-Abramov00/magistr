function res = make_sign(D,RT,samcount,fd)
freq=[30,5,15,25,45,55];

time_begin = rand()*1e-6; %mcs, simulator of start query
delaysample = ceil(time_begin*fd) % номер отчета задержки 
SPR = floor(RT*fd) % samplesize for repeat signal
delaysample = ceil(mod(delaysample,SPR)) % samplesize for delaysample 
res = gen_period(freq(sub2ind([1,6],1,1)),D,0.3,fd);

periodCount = ceil((delaysample+samcount)/SPR)

if delaysample+samcount>SPR
  i=2;
    for k=1:1:periodCount-1
        ind = sub2ind([1,6],1,i)
        res= [res, gen_period(freq(ind),D,RT,fd)];
        i=i+1;
    end
end
figure()
% subplot (2,1,1)
    res = res (delaysample:samcount+delaysample-1); 
    a= res(1200:1:end);
    b=res(600:1:end-600);
    %res(1200:1:end)= b;
    res(100:1:600)=0;
 
    plot(res)
    xlim([0 samcount]);
% subplot (2,1,2)
%     stem (fftshift (fft (res)))

    
end
