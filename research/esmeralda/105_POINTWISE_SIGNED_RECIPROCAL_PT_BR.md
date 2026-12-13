# Etapa 105 — Cancelamento pontual do contraste assinado em âncoras subpolinomiais por discrepância recíproca

13/12/2026. HEAD inicial confirmado 53a753e7bed9b619a0a87fd8b51a9d9b200a3418 (104); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 97, 99, 100, 103 e 104. A suavização de 104 exige M/(pqK) crescer. Nesta rodada abandonamos a suavização e não usamos Fourier do kernel físico. Usamos a assimetria do contraste S: basta sinal de Liouville em UM bloco. Dedução incondicional quanto a RH, sujeita a revisão independente, reutilizando o orçamento de defeitos de liberdade de quadrados da etapa 97. Não se usa 65/77.

## 1. Enunciado e alcance

Fixe N<=n<2N, L=log log N, P0=log²(2N), Z=N^(1/L²), P0<p<q<=Z primos, d=pq. H=2n+1, t=dUV, W_n(t)=30 v²(1-v)² com v=(t-n²)/H na janela aberta, tau(x)=max(0,min(2log p,log d-|x|)). Pares U,V ordenados, P^-(UV)>q. Defina S_w(n;N) como em 99, com peso lambda(V) W_n(t) tau(log(U/V)) e mu²(t)=1.

Resultado: para TODA janela individual,

    sup_{N<=n<2N} |S_w(n;N)|/H = o(1).                       (1)

No modelo relaxado sem liberdade de quadrados obtemos O_A(log^(-A) N) para qualquer A fixo. A restauração custa o(1). Esta faixa Z é maior que exp(log^a N) de 104. O projetor por simetria de 99 identifica S_w com a contribuição assinada real do setor par nessas âncoras, inclusive com o primorial otimizado de 82/83 (inativo para p>P0). Não há uniformidade em Q arbitrário. O contraste C_w com lambda(U)lambda(V) NÃO está incluído. Não afirmamos que a massa triangular par seja metade em cada janela.

## 2. Lema de fase recíproca com sinal de Liouville

Sejam d,l1,l2=N^o(1) positivos (inteiros), T entre n² e (n+1)², 1<=k<=N^(1/100). Em qualquer subintervalo J da faixa [n/(2d l2), 2(n+1)/l2], vale

    sum_{v in J} lambda(v) e(k T/(d l1 l2 v)) << N^(99/100+o(1)),    (2)

onde e(x)=exp(2 pi i x). A mesma estimativa, sem lambda, segue imediatamente do teste de segunda derivada. Os o(1) são uniformes se d,l1,l2 possuem majorantes uniformes N^o(1). Prova a seguir; não se supõe uma estimativa externa para Möbius em fase recíproca.

Divida em O(log N) blocos diádicos X<=v<=2X, X=N^(1-o(1)) até fatores constantes. Pela identidade lambda=mu*1_square, descarte a>N^(1/100) na soma sobre v=a² m: custo O(X N^(-1/100)+sqrt X), contando múltiplos de a² inclusive restos de pisos. Para a<=N^(1/100) resta

    sum_{m in J/a², m~Y} mu(m) e(C/m), Y=X/a²,
    C=k T/(d l1 l2 a²).

Temos N^(98/100-o(1))<=Y<=O(N), F0=|C|/Y entre N^(1-o(1)) e N^(101/100+o(1)). Pretendemos O(Y N^(-1/80+o(1))). Usamos a identidade exata de Vaughan para Möbius com W=floor N^(1/10):

    mu = 2 mu_{<=W} - mu_{<=W}*mu_{<=W}*1 + mu_{>W}*mu_{>W}*1.

Deriva-se de mu*1=delta, expandindo os dois truncamentos. O primeiro termo não ocorre em m~Y. O tipo I tem divisor exterior b<=W², coeficiente <=tau_div(b); no índice interno r~Y/b=T1, fase C/(b r), segunda derivada de módulo comparável a F0/T1². Pelo teste de segunda derivada, a soma em qualquer subintervalo é O(sqrt(F0)+T1/sqrt(F0)); T1>=N^(78/100-o(1)). A economia relativa é pelo menos N^(-27/100+o(1)), e a soma exterior, usando tau_div=N^o(1), preserva economia superior à requerida.

No tipo II os coeficientes são mu_{>W}(u) e (mu_{>W}*1)(v), ambos suportados em índices >W e de módulo <=tau_div. Em uma caixa diádica, escreva M para o MAIOR dos dois tamanhos e D para o menor; MD~Y, M>=N^(49/100-o(1)), D>=W/2. Após Cauchy-Schwarz no índice de tamanho M, expandindo o quadrado, as diagonais têm custo relativo O(N^o(1)/D). Cada par distinto l,l'~D dá uma soma sem coeficientes no índice x~M, sobre um intervalo (interseção de bandas m=xl ou xl' em J/a²), com fase

    f(x)=C(1/l-1/l')/x, F=|C(1/l-1/l')|/M ~ F0 |l-l'|/D.

Logo F<=N^(101/100+o(1)), M/F << MD/F0 <= N^o(1), inclusive quando |l-l'|=1. O teste de segunda derivada sozinho pode falhar quando M~sqrt N: sqrt F pode ter ordem M. Aplique primeiro a desigualdade de diferenças de van der Corput com R=floor N^(1/10), extensão por zero fora do intervalo. A diferença f(x+r)-f(x) tem segunda derivada de módulo comparável a F r/M³ para 1<=r<R, pois f''(x)=2 C(1/l-1/l')/x³ e x~M. A segunda derivada aplicada à interseção de intervalos dá

    |corr_r|/M << sqrt(F r/M³) + sqrt(M/(F r)).

A desigualdade de diferenças (obtida por Cauchy-Schwarz na soma de R translações) dá

    |sum e(f(x))|²/M²
       << 1/R + sqrt(F R/M³) + sqrt(M/F)/sqrt R
       << N^(-1/20+o(1)).

Aqui o segundo termo é N^(-18/100+o(1)); o terceiro N^(-1/20+o(1)). Portanto cada correlação fora da diagonal na expansão do tipo II é O(M N^(-1/40+o(1))). Voltando ao primeiro Cauchy-Schwarz, o tipo II é O(MD N^(-1/80+o(1))), pois D>=W/2. Todas as caixas e coeficientes divisores custam N^o(1). Some a<=N^(1/100) usando sum 1/a²=O(1) e acrescente a cauda descartada: obtém-se (2). Não há exigência de comprimento mínimo de J; os testes de derivadas valem para subintervalos e as diferenças foram feitas com extensão por zero.

## 3. Discrepância assinada e contagem de uma janela

Fixe p,q, camada 0<=s<2log p e subintervalo (A,B] de [n²,(n+1)²], h=B-A. A condição tau(log(U/V))>s equivale a

    sqrt(t) exp(s/2)/d < V < sqrt(t) exp(-s/2).

Podemos congelar sqrt(t) em n nos dois extremos e contar V na banda fixa (a,b)=(n exp(s/2)/d,n exp(-s/2)). As duas fronteiras movem-se por no máximo 1, de modo que O(1) valores de V diferem; cada um possui O(1) parceiros U, pois dV>=n-O(d) e H/(dV)=O(1). O erro de contagem é O(1) também sob divisibilidade e sinais. Isto vale para todos os s, inclusive bandas estreitas.

Imponha l1|U,l2|V, escreva V=l2 v. A contagem de U é

    floor(B/(d l1 l2 v))-floor(A/(d l1 l2 v))
      = h/(d l1 l2 v)+{A/(d l1 l2 v)}-{B/(d l1 l2 v)}.    (3)

Multiplique por lambda(l2)lambda(v). Para cada extremo T=A,B, aplique Erdős-Turán aos dois subconjuntos de v da banda fixa com lambda(v)=+1 e -1, separadamente. Os respectivos somatórios exponenciais são metade da soma não ponderada mais ou menos a soma de (2). Com K=floor N^(1/100), a discrepância absoluta é O(N/K + sum_{k<=K} N^(99/100+o(1))/k)=O(N^(99/100+o(1))). A integração da discrepância da distribuição em [0,1) majoriza o erro ao substituir cada parte fracionária por 1/2, inclusive resíduos exatamente zero (usar a convenção semiaberta). Os dois 1/2 cancelam em (3). Resulta

    sum lambda(V) = lambda(l2) h/(d l1 l2)
                    sum_{a/l2<v<b/l2} lambda(v)/v
                    + O(N^(99/100+o(1))).                 (4)

Aqui a soma à esquerda ainda não tem condição de rugosidade. A mesma fórmula sem sinal tem termo principal h log(b/a)/(d l1 l2)+O(1), por soma harmônica na faixa v>=N^(1-o(1)). Prefixos longos de Liouville satisfazem sum_{v<=x}lambda(v)<<_A x/log^A x, por lambda=mu*1_square, TNP clássico para mu, dividindo a em <=x^(1/4) e sua cauda. Por soma parcial,

    |sum_{a/l2<v<b/l2}lambda(v)/v| <<_A (1+log d)/log^A N.

Em particular (4) ganha sobre a contagem natural h/d mesmo quando h=H e M=1, sem depender de intervalos curtos de Liouville.

## 4. Restaurar rugosidade por Bonferroni

r(UV)=numero de primos <=q que dividem UV. Para k_B=2 ceil(C_A log log N) par, o polinômio P=sum_{j<=k_B}(-1)^j binom(r,j) majora 1_{r=0}, e a diferença é <=binom(r,k_B). É legítimo aproximar o filtro dentro da soma ASSINADA pois o erro em módulo é majorado pela soma POSITIVA de binom(r,k_B).

Cada termo 1_{e|UV}, e sf suportado em primos <=q, expande-se pela identidade 1_{r|UV}=1_{r|U}+1_{r|V}-1_{r|U}1_{r|V}. Assim tem até 3^omega(e) termos de divisibilidade l1,l2<=q^k_B=N^o(1). O número total de termos é N^o(1) (<=q^k_B 3^k_B vezes constante), de modo que o resto de (4) somado ainda é N^(99/100+o(1)). No principal assinado usamos a soma dos valores absolutos dos coeficientes ponderados por 1/(l1l2), limitada por prod_{r<=q}(1+2/r+1/r²)<<log²(2q), não por N^o(1). Isso dá

    <<_A h(1+log d) log²(2q)/(d log^A N) + N^(99/100+o(1)).

Para o erro positivo de Bonferroni, use a versão sem sinal de (4) e conserve os sinais internos da expansão do indicador de e. O principal comum é h log(b/a)/d multiplicado por g(e)=prod_{r|e}(2/r-1/r²). Somando omega(e)=k_B, obtemos <= (sum g(r))^k_B/k_B!, menor que log^(-A-10) N com C_A suficientemente grande, por Mertens (sum g(r)<=2 log log N+O(1)). O resto é novamente N^(99/100+o(1)). A faixa Z=N^(1/L²) permite q^k_B=N^o(1) para cada A fixo; não se pode trocar automaticamente Z por uma potência fixa de N.

Concluímos para cada camada e subintervalo, no modelo relaxado, cota em módulo

    <<_A H(1+log d) log²(2q)/(d log^A N) + N^(99/100+o(1)).

Integre as camadas s até 2log p, e os superníveis do kernel W_n (intervalos; 0<=W_n<=15/8), usando a cota uniforme acima. Usar (A,B] em vez de extremos abertos custa O(1) por fronteira na contagem da banda congelada por divisibilidade? Para um extremo T inteiro a multiplicidade total pode ser tau_div(T)=N^o(1), não necessariamente O(1); este custo é absorvido no resto N^(99/100+o(1)). Alternativamente, para quase todos os níveis do kernel não há extremos inteiros. O kernel se anula nos quadrados extremos. Some as âncoras: Z²=N^o(1) absorve a soma dos restos, e o principal, usando sum_{p<=Z}1/p=O(L) e log d,log q,log p=O(log N), é O_A(H log^(4-A) N L²). Escolha A maior que a economia desejada mais 6. Isto demonstra a cota relaxada arbitrariamente logarítmica.

## 5. Restauração, alcance e limites

A etapa 97, seção 4, fornece o(H) para o defeito de liberdade de quadrados dessas mesmas âncoras, para peso 1 ou W. Em particular o custo dos primos repetidos q<r<=n^(1/100) tem principal O(H L sup_{q>P0} log² q/q)=o(H), com resto n^(3/4+1/100+o(1)); para r maiores usa-se a contagem de divisores quadrados e a cota de divisores, como ali. Reutilizamos esse orçamento, sem revisão independente integral nesta rodada. Multiplicar por lambda(V) não o aumenta. Isso conclui (1) e o projetor da etapa 99 identifica a parcela par assinada. Não se restaura a paridade na massa absoluta; não se obtém cota pontual de C_w, nem conclusão sobre a proporção par em cada janela.

A diferença frente à etapa 104 é real: M=1 e todo o corte subpolinomial original de 97, para S_w. A mudança explora a discrepância de pisos no bloco SEM sinal; a aplicação a C_w exigiria controlar a correlação com lambda(U) em vez de contar U por pisos. Não se conclui controle de todas as âncoras p,q, semiprimos, fatores repetidos ou quadrados próprios R_Q da inversão 35. E_Q/H<2 permanece em aberto. Sem revisão independente, prioridade científica estabelecida, certificação Lean ou limiar efetivo. Legendre e RH não foram demonstradas.

## 6. Fontes e testes

Conferidos visualmente: Green e Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), p.1877, identidade de Vaughan, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Green–Tao, The Möbius function is strongly orthogonal to nilsequences, preprint p.2, https://arxiv.org/pdf/0807.1736 (apenas TNP clássico para mu). O lema recíproco é dedução desta rodada, não atribuído a esses autores; não se afirma novidade bibliográfica.

O corpo de run em reciprocal_signed_discrepancy_test.js foi executado em V8 duas vezes; resultado da segunda execução:

{
  "square": 12000,
  "vaughan": 72000,
  "bonf": 202500,
  "band": 60405,
  "floor": 392131,
  "projector": 2590,
  "derivative": 35136,
  "phase": 35136,
  "cs": 64,
  "maxPhaseError": 2.8919089345436078e-12
}

Testes exatos de convolução, Vaughan inclusive para n<=W, Bonferroni, pisos com resíduos inteiros, congelamento de banda para s=log(ell) e projetor por simetria. Os produtos inteiros testados cabem abaixo de 2^53. Testes numéricos de diferença de fase, segunda derivada e desigualdade de diferenças com tolerâncias explícitas. Não simulam o regime assintótico nem certificam as estimativas analíticas. Sem execução independente em Node/Lean; nenhum merge, force, PR upstream ou build remoto solicitado.
