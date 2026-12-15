# Etapa 168 — Crivo recíproco semiprimo com custo ponderado de MMC

15/12/2026. HEAD inicial 1fc4ffd9ca46c19e4b472f9729e431b06f64f995 (167), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 110–111, 120, 123, 134, 137, 146, 166–167. Complementamos a 167 no extremo superior da distribuição semiprima. Não assumimos RH. Nenhuma reivindicação de prioridade ou certificação formal.

## 1. Resultado pontual

Notação 35/167: H=2n+1, L=log n, W(t)=30v²(1-v)², v=(t-n²)/H no suporte, C_Q=sum_{(a,Q)=1}a^-2. Para .9<=v0<v1<=1 fixos, denote T_Q(v0,v1) a massa ABSOLUTA sum W(t)|A(t)| sobre t=a²pq, p<q primos distintos, (t,Q)=1, n^v0<p<=n^v1 na janela aberta. A decomposição é única.

Demonstramos
    limsup_{n->infty} sup_Q T_Q(v0,v1)/(H C_Q)
      <= integral_{v0}^{v1} 96/[1+21(1-u)] du.              (1)

Para a>=2 apenas, o argumento dá a mesma integral vezes C_Q-1, mais erro aditivo uniforme o(H) antes de dividir por H. Mais precisamente T_Q/H <= (integral+o(1)) C_Q + o(1), e analogamente para repetidos. Q arbitrário inclusive móvel. A cota vale também para a contribuição assinada por desigualdade triangular, não por positividade presumida. Não afirmamos erro relativo uniforme para bandas móveis de largura tendendo a zero.

Em particular para v1=1, v0=1-eta, 0<eta<=.1 fixo, a constante é
    J(eta)=(32/7) log(1+21 eta).

Para eta=1/40, J<1.93 (antes 104 eta=2.60 pela etapa 110). Para eta=.1, J<5.18 (antes 10.4). Em ambos os casos são limites superiores assintóticos para o MESMO setor, não medidas empíricas; para Q=1 o fator C_Q=zeta(2) não pode ser descartado. Para Q primorial até z>=100, C_Q<=1.01 e a banda eta=1/40 cabe abaixo de 2H. Isso não dá cota da união das bandas da 167 e desta etapa, muito menos de E_Q completo.

## 2. Entrada recíproca com dependência em MMC

Fixe .9<=u<=1, a<=T=L^4, I um intervalo de primos em [n^.9,n^u]. Seja J=(Y1,Y2] subintervalo da janela, h=Y2-Y1; para l<=D², D=floor(n^sigma), defina
    C_l=sum_{p in I} log p [floor(Y2/(a²lp))-floor(Y1/(a²lp))].

Ponha K=floor(n^k) com k>0 fixo. Para Y um extremo, j<=K, x=jY/(a²l). Granville–Ramaré, Teorema 9 p.5 com índice 2, dá para y<=y'<=2y e y<=x^(3/5)/5
    |sum_{y<m<=y'} Lambda(m)e(x/m)| << y^(19/24) x^(1/12) log^(11/4)(16y).
A condição é satisfeita uniformemente se 5u+6sigma<6, pois x>> n^(2-2sigma)/L^8 e y<=n^u. O fator log e a soma de caixas diádicas custam n^o(1); retirar potências próprias custa O(n^(u/2+o(1))). Logo a soma sobre p tem cota
    n^o(1)[n^(19u/24+1/6) j^(1/12) l^(-1/12) + n^(u/2)].
Aqui descartamos a melhora a^(-1/6), não a de l. Erdős–Turán ponderado por log p, como na 110 (replicação racional, continuidade e integração dos níveis do resto fracionário, incluindo extremos), seguido da soma de j^(1/12)/j << K^(1/12), fornece
    C_l = h/(a²l) sum_{p in I}log p/p + O(n^o(1)[
      n^(u-k) + n^(19u/24+1/6+k/12) l^(-1/12) + n^(u/2)]).
A massa de truncagem é <=n^(u+o(1))/K. Nenhuma assíntota de pares de primos é assumida; a distribuição é de divisibilidade do cofator inteiro, uniforme inclusive em J curto.

## 3. Economia agregada no crivo de Selberg

Reutilizamos a diagonalização explícita da 110 §4, com pesos xi_i, i<=D, |xi_i|<=1, xi_1=1 e sum xi_i xi_j/[i,j]=1/G(D), G(D)=sum_{r<=D}mu²(r)/phi(r)=log D+O(1). Para q primo>D a forma (sum_{i|q}xi_i)^2 é 1, e para todo inteiro é não negativa. Descartar q>p e filtros (pq,Q)=1 no majorante é lícito; q físico>p>=n^.9>D. Mantemos (a,Q)=1.

Na expansão, l=[i,j]. Ao invés de cobrar D² no termo de Fourier, use, para 0<b<1,
    sum_{i,j<=D} [i,j]^(-b) <<_b D^(2-2b).
Prova: escreva i=gr,j=gs, gcd(r,s)=1, [i,j]=grs. Descartar a coprimalidade e usar sum_{r<=D/g}r^-b << (D/g)^(1-b) dá D^(2-2b) sum_g g^(-2+b), convergente. Para b=1/12 a potência é 11/6. Não se assume densidade probabilística de MMC.

Portanto sum_{p in I,q primo>D, a²pq in J}log p é <=
    h/[a² G(D)] sum_{p in I}log p/p + O(n^o(1)[
      n^(u-k+2sigma) + n^(19u/24+1/6+k/12+(11/6)sigma)
      + n^(u/2+2sigma)]).

Escolha sigma0(u)=11/24-7u/16; sigma=sigma0-eps, k=u+2sigma-1+eps, eps>0 fixo suficientemente pequeno (por exemplo .0001 em todo [.9,1]). Os dois primeiros expoentes são EXATAMENTE 1-eps e 1-23eps/12; u/2+2sigma<1 e 5u+6sigma<6. Ambos parâmetros são positivos, sigma<.9. Todas as condições têm folga uniforme no compacto. Com a cobrança antiga D² e os mesmos parâmetros, o segundo expoente aumenta por sigma/6 e supera 1 para eps=.0001 em todo [.9,1]. Assim a economia não é somente escolher K diferente. No extremo u=1, sigma0=1/48 em vez de 1/52 na 110; o coeficiente local 2/sigma0 é 96 em vez de 104. A escolha variável por banda é outra economia real.

## 4. Transferência à massa centrada

Para a<=L^4, p>=n^.9, temos p,q>a e a identidade por quartetos da 110–111 (A=(1/2)sum lambda(d)|log(t/d²)|) dá |A(t)-2log p|<=2 tau(a²)log a. Com tau(a²)<<a^(1/8) e log p>=.9L, segue |A|<=(2+o(1))log p uniformemente. Para a>L^4, a cota global |A|<=2 tau(a²)log p e a contagem de representações da 111 dão cauda O(L[H T^-7/8+n^3/4+n^19/24])=o(H), uniforme em Q. A cauda não pressupõe q>n nem coprimalidade.

Particione [0,1] em M partes fixas para majorar W por Darboux superior; aplique o resultado da §3 a cada pedaço J e multiplique pelo majorante (2+o(1))log p (o log p já está na soma). Para I=(n^v,n^u], Mertens ponderado dá sum log p/p=(u-v)L+O(1). Somar em a<=L^4 mantendo o filtro custa C_Q no principal e apenas polilogaritmos nos erros de potência. Dividir por H e tomar limsup em n, depois M->infty e eps->0, dá cota de banda 2(u-v) C_Q/sigma0(u). Para toda a>=2 a mesma prova restringe a antes de somar; o principal é C_Q-1.

Particione [v0,v1] por uma malha FINITA e use seu extremo superior u em cada cota. 2/sigma0(u)=96/[1+21(1-u)] é contínua crescente. A soma dos erros é o(H) uniforme em Q para cada malha e eps fixos. Refine a malha só depois dos limites precedentes: os principais são somas superiores de Riemann convergindo à integral (1). Não se introduz um número crescente de parâmetros no teorema de Granville–Ramaré. Para eta fixo o integral é J(eta); para eta muito pequeno esta cota não substitui automaticamente a estimativa uniforme de 110 com resto O(1/L).

## 5. Evidências e referências

Código semiprime_weighted_lcm_168.js, corpo run executado repetidamente no V8, saídas coincidentes:
{"budgets":1001,"unweightedFailures":1001,"pairs":40000,"grouped":40000,"distinctLcm":9266,"rectangles":20000,"scale":"1000000000000","eta025":{"lower":"1929075987306","upper":"1929158620256"},"eta10":{"lower":"5171798786995","upper":"5172449119574"}}

1001 valores racionais de u na malha [.9,1], checando as igualdades de expoentes e condições de domínio com BigInt, eps=.0001; em todos a cobrança antiga com os novos parâmetros falha. As 40000 duplas i,j<=200 foram comparadas com a enumeração independente de g,r,s coprimos, incluindo distribuição de multiplicidades do MMC. São verificações finitas de identidades, não demonstração da desigualdade assintótica. Os dois certificados integrais usam 10000 retângulos esquerdos/direitos cada, aritmética BigInt com arredondamento dirigido a 10^-12. Os intervalos resultantes são [1.929075987306,1.929158620256] e [5.171798786995,5.172449119574]. A integral exata é logarítmica, não depende do experimento.

Fonte primária visualmente conferida: A. Granville e O. Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9 p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 . A diagonalização de Selberg e a assíntota de G são as provas internas da 110; não foram revalidadas por revisor independente. Para a escala de raiz quadrada dos quadrados próprios, também consultamos Carneiro–Milinovich–Soundararajan, Fourier optimization and prime gaps, https://arxiv.org/abs/1708.04122 , §1.2, que registra 36/11 de Iwaniec. Não encontramos nesta consulta uma melhora pontual aplicável a R_Q; isso não constitui prova de inexistência de outro método.

## 6. Saldo

Ganho: cota absoluta pontual de uma banda real de E_Q, inclusive repetidos, com redução da constante superior de 2.6 para <1.93 na banda eta=.025 e de 10.4 para <5.18 em eta=.1, antes do fator C_Q. A desigualdade global E_Q/H<2 continua aberta, assim como a melhoria de R_Q, limiar efetivo, revisão independente e Lean. Decisão: manter o custo ponderado e examinar o intervalo intermediário com estimativas apropriadas a cada escala; a combinação de majorantes positivas de bandas não fecha o orçamento global. Nenhum merge, force, PR upstream, build remoto solicitado ou despesa externa.
