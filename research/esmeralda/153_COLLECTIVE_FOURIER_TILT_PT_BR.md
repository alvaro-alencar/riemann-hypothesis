# Etapa 153 — Cancelamento coletivo por Fourier e inclinação da cardinalidade

15/12/2026. HEAD inicial 6dd1a91589f3e38a7fbc1a043373984381b850bf (152), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas integralmente 150–152. Resultado novo no caderno: a contribuição absoluta de TODA a classe J_all de 150 é o(H) para cada K fixo, se válido o crivo bilateral interno. Não reivindicamos prioridade bibliográfica nem auditoria independente desse crivo. O lema de cancelamento de Euler abaixo é independente dele.

## 1. Enunciado

Use H=2n+1, z~delta log n, Z=(log n)^K, K>1 fixo, Y=exp(log n/(loglog n)^2) e J_all da 150: soma de W(t)|A(t)| sobre t livres de quadrados na janela, omega(t)>=4 par, (t,Q_z)=1 e dois menores primos p<q<=Z. Aqui A(t)=sum_{h|t,h²<t} lambda(h) log(t/h²). Então, sem RH, condicionado à validade das estimativas internas de 147–152,

    J_all/H -> 0   (n->infty, K fixo).

A conclusão é estritamente mais forte que as constantes positivas das etapas 150–151. A ordem de limites é essencial: n->infty com K,R,m fixos, depois R->infty e somente então, se desejado, K->infty. Não cobre K=K(n) crescente, não fornece taxa efetiva em n, nem controla E_Q inteiro.

## 2. Redução de 152 e escolha adaptativa

Use a expansão assinada F_2=T, F_j(x)=F_{j-1}(x-a_j)-F_{j-1}(x+a_j), a_j=log r_j, T(x)=max(0,min(2alpha,alpha+beta-|x|)), alpha=log p, beta=log q. Defina rho_j=||F_j||_1/(2^j alpha beta). A normalização torna rho_j não crescente, em [0,1]. O sinal menos é indispensável: lambda(r_j)=-1. A integral de T é 4alpha beta.

A 152 dá, para cada m fixo, J_all/H <= B_m(n,K)+o(1), com
    B_m = 2/G(D)^2 sum_{z<p<q<=Z} alpha beta P(q)/(pq) E_q[rho_j],
    P(q)=prod_{q<r<=Y}(1+2/r), j=min(m,2+|S|).

S é uma seleção FINITA AUXILIAR de primos q<r<=Y por Bernoullis independentes, probabilidades 2/(r+2). Não é uma hipótese sobre a distribuição de fatores na janela; é exatamente o produto de Euler positivo do majorante. Todos os erros de 152 são para m fixo e a cauda d>n^(1/50) já é o(H) pela 150.

Fixe R>2, M=ceil(4 log R), m=2+M. Para n suficientemente grande, q^R<=Y uniformemente q<=Z. Seja S_R=S intersecção (q,q^R], N_R=|S_R|. Se N_R<=M, as primeiras min(M,|S|) escolhas contêm todas as de S_R, portanto rho_j <= rho(S_R) por monotonicidade, independentemente das escolhas posteriores. Se N_R>M, basta rho_j<=1. Assim não é preciso obter nenhuma estimativa de discrepância uniforme em m crescente com n.

## 3. Lema de Fourier e momento inclinado

Reescale x por beta; a=alpha/beta em (0,1]. Defina g_0(x)=T(beta x)/(4alpha), densidade trapezoidal de massa 1, convolução das densidades uniformes em [-a,a] e [-1,1]. Para cada r em S_R ponha b=log r/log q, e aplique D_b g=(g(x-b)-g(x+b))/2. Seja g_S o resultado; ||g_S||_1=rho(S_R)<=1 e seu suporte está em [-a-1-sum b,a+1+sum b]. As duas igualdades decorrem exatamente da escala e da normalização de rho, não de uma aproximação.

Use Fourier hat g(xi)=integral g(x)e^(-i xi x)dx. Temos
    hat(D_b g)=-i sin(b xi) hat g,
    |hat g_0(xi)|²=sinc(a xi)^2 sinc(xi)^2<=min(1,xi^(-2)),
com sinc(0)=1. Para t>1 fixo, por independência FINITA,
    E_q[t^N_R |hat g_S(xi)|²] =
    |hat g_0(xi)|² prod_{q<r<=q^R} [1+2(t sin²(b xi)-1)/(r+2)].

Para cada R,xi,t fixos, a medida sum_{q<r<=q^R} (1/r) delta_{log r/log q} converge fracamente a db/b em [1,R], uniformemente q>=z->infty: a cumulativa em [1,u] é log u+O(1/log q), pela fórmula de Mertens da 150. O log do produto acima difere de sum 2(t sin²-1)/r por O_t(sum_{r>q}1/r²)=o(1). Portanto o produto converge uniformemente em q>=z (para xi fixo) a
    exp(2 integral_1^R (t sin²(b xi)-1) db/b)
    = R^(t-2) exp(-t integral_1^R cos(2b xi) db/b).

A integral de cosseno tem cota INFERIOR absoluta uniforme: para xi=0 é log R>=0; se xi!=0, substitua u=2|xi|b, descarte a porção u<=1 onde cos u>=0, e integre cos u/u por partes no restante u>=1, obtendo valor >=-3. Assim o limite do produto é <=e^(3t)R^(t-2) para todo xi. O produto finito também é limitado por C_(R,t), independentemente de xi e q grande, pois cada fator <=1+2(t-1)/(r+2) e a soma de 1/r é O_R(1). Por Plancherel, Tonelli e convergência dominada com o envelope min(1,xi^-2), temos
    limsup_{z->infty} sup_{q>=z, 0<a<=1} E_q[t^N_R ||g_S||_2²]
         <= C_t R^(t-2).
Aqui o sup em a é legítimo porque removemos |hat g_0|² pelo mesmo envelope integrável ANTES de tomar limites. Para q^R<=Y, esta distribuição é exatamente a marginal de S_R; fora disso o enunciado do lema pode ser lido para a seleção finita em (q,q^R] isoladamente.

## 4. Separar a cardinalidade típica é essencial

Usar t=1 e Cauchy-Schwarz com suporte O(R log R) não fornece economia: o segundo momento R^-1 é crítico. A solução é inclinar o momento e excluir a cauda de N_R pequeno, que domina o segundo momento bruto.

Para u>0 fixo, E_q[u^N_R]=prod(1+2(u-1)/(r+2)) -> R^(2(u-1)), pela mesma Mertens, uniformemente q>=z. Ponha c=t=3/2. Markov com u=c/2=3/4 dá
    limsup sup_q P(N_R<c log R) <= R^(-I(c)),
    I(c)=2-c+c log(c/2)>0.
Markov com u=2 dá para N_R>M>=4 log R a cota R^(-I(4)), I(4)=4 log 2-2>0.

No evento c log R<=N_R<=M, comprimento de suporte <=2(2+MR). Cauchy-Schwarz espacial e depois na esperança:
    E[||g_S||_1 1_event] <= sqrt(2(2+MR) E[||g_S||_2² 1_event])
      <= sqrt(2(2+MR) R^(-c log t) E[t^N_R ||g_S||_2²]).
Pela seção 3 seu limsup uniforme é O(sqrt(log R) R^(-eta)),
    eta=(1-t+c log t)/2=(1-3/2+(3/2)log(3/2))/2=0.054098831...>0.
A positividade vem de t log t - t +1>0 para t>1 (derivada log t). Os eventos extremos custam apenas suas probabilidades, pois rho<=1. Concluímos
    limsup_{n->infty} sup_{z<p<q<=Z} E_q[rho_j]
       <= eps(R) := R^(-I(3/2)) + R^(-I(4)) + C sqrt(log R) R^(-eta)
       ->0 (R->infty).

I(3/2)=0.068476891... e I(4)=0.772588722... . O lema de Euler e Fourier é incondicional, sem suposição sobre primes em intervalos curtos nem RH. A fórmula limite tem a interpretação de um processo de Poisson de intensidade 2 db/b, mas a prova acima só usa produtos finitos e Mertens.

## 5. Transferência ao majorante aritmético

Todos os pesos de B_m são não negativos. Sua soma com rho=1 é B_2(n,K)->C2(K)=2(log K+1/K-1), pela 150. Assim para cada R fixo,
    limsup J_all/H <= limsup B_m <= C2(K) eps(R).
Agora deixe R->infty: conclui-se limsup J_all/H<=0. Como J_all>=0, obtemos o limite zero. Nenhuma troca de sup e limite em m sem justificativa: cada R determina m FIXO na aplicação do crivo, e cada desigualdade de limsup vale para o mesmo J_all. Nenhuma contradição com a 152, que demonstra obstrução ao deixar K->infty para m FIXO, enquanto aqui K é fixado primeiro e m pode ser arbitrariamente grande depois.

## 6. Evidência executada

Código collective_fourier_tilt_test.js, commit d9ad31fa2b8b23bb8b59316d8cee057dddff41cf, blob 8ce5ed10097c37a80b4708c70e7c0a24a7ddcdf3. Executado em V8 antes da publicação e novamente diretamente do arquivo recuperado no GitHub; ambas as saídas coincidem. Resumo:
    {"geom":3600,"crossings":4870,"fourier":10800,"maxError":1.1142008641830753e-15,"euler":10,"subsets":2046}
A norma L1 é integrada exatamente em cada célula inteira, inclusive cruzamento interior de sinal por fórmula racional (a²+b²)/(a+b) para o dobro da área; L2² é integrada pela fórmula quadrática exata. As 3600 transições testam contração com BigInt, 4870 células cruzam sinal. Os 10800 testes de multiplicador são de DFT amostrada em ponto flutuante, não certificam Plancherel contínuo. Os 10 produtos de Euler inclinados com fatores racionais são exatos, enumerando 2046 subconjuntos. O diagnóstico de produto sobre primos até 10^6, q=10,30,100, R=2,3, compara log do produto finito com integral por ponto médio; por exemplo R=3, xi=0.4, q=100: -0.7096712829580273, limite numérico -0.727825645642457. Isso não certifica a convergência assintótica, crivo ou conjectura.

Fontes primárias conferidas visualmente: M. Westcott, The probability generating functional, J. Austral. Math. Soc., p.453, eq.(7), DOI 10.1017/S1446788700011095, https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BD336CFA37F0F671D73D5858ECA7A866/S1446788700011095a.pdf/the-probability-generating-functional.pdf (interpretação Poisson, desnecessária à derivação finita); M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (Shiu, usado na cauda da 150, não no novo lema).

## 7. Decisão e limites

O cancelamento coletivo com inclinação da cardinalidade supera a constante positiva para cada corte polilogarítmico FIXO, sem uma família de novas subdivisões. Próximo gargalo: q além de qualquer potência fixa de log n. Para avançar, estudar estimativas quantitativas uniformes de Mertens oscilatório e crescimento de R,m, ou outro tratamento da região q grande. Não se reivindica uniformidade K(n) nem limiar efetivo; os erros de crivo das etapas anteriores precisam de auditoria independente. Nenhum ganho em R_Q ou prova global de E_Q/H<2, nenhum Lean, Legendre/RH permanecem em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
