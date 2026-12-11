# Etapa 53 — Quadrados próprios na janela suavizada e obstrução local de paridade

11/12/2026. Base d0c506f6d51c3fc44dc7238a4654fdcaf3450f28. Lidas Etapas 52, 51, 45, 48, 35, 34, 32, 33 e 36, entre outras. Novo controle em média quadrática com exceção comum a TODOS os módulos de uma faixa polinomial, incluindo os quadrados próprios originais da Etapa 35. Não é estimativa em toda janela. A consequência para a barreira de paridade é local, com o kernel original, não apenas macroscópica como na Etapa 52. Prova em texto, sujeita a revisão independente; sem alegação de originalidade.

## 1. Enunciado e quantificadores

Fixe N inteiro grande, N<=n<2N, H_n=2n+1, W_n(t)=w((t-n²)/H_n), w(v)=30v²(1-v)² em [0,1] e zero fora. Use A(t), E_Q, S_Q, R_Q da Etapa 35, com C_Q=sum_{a>=1,(a,Q)=1}1/a²=zeta(2) prod_{p|Q}(1-p^-2). A projeção ímpar exata de A é S_Q+R_Q. Escreva L=log log N e M_N(n)=sup_{1<=Q<=n^(1/20)} max(|S_Q(n)/H_n-1|, |R_Q(n)/H_n-(C_Q-1)|).

**Proposição incondicional:**

    sum_{N<=n<2N} M_N(n)^2 << N (L/log N)^2.

Em particular, existe um conjunto de no máximo O(N L^6/(log N)^2) bases n, fora do qual, simultaneamente para todos 1<=Q<=n^(1/20),

    S_Q(n)/H_n = 1+O(L^-2),
    R_Q(n)/H_n = C_Q-1+O(L^-2),
    (S_Q(n)+R_Q(n))/H_n = C_Q+O(L^-2).

Os módulos podem variar com n e não há união de N^(1/20) conjuntos excepcionais. Esta é uma melhora de informação sobre os quadrados próprios em quase todas as janelas: a Etapa 35 dava limsup pontual R_Q/H<=4(C_Q-1) para Q fixo. Não substituímos essa cota pontual pelo novo limite fora do conjunto excepcional. Sob RH, usando a Etapa 32, o número de exceções da conclusão pode ser reduzido a O_epsilon(N^epsilon) para todo epsilon>0 (seção 5). Nem mesmo essa última estimativa elimina exceções.

## 2. Transferência de Zaccagnini para janelas disjuntas reescaladas

Fonte primária: Alessandro Zaccagnini, Primes in almost all short intervals, Acta Arithmetica 84 (1998), 225–244, DOI 10.4064/aa-84-3-225-244, página 225, https://matwbn.icm.edu.pl/ksiazki/aa/aa84/aa8432.pdf . Enunciado conferido visualmente (a tentativa no espelho Biblioteka Nauki falhou, mas o PDF ICM foi recuperado e a página inicial visualizada). Usamos o teorema com epsilon(x)=0:

    integral_X^{2X} |pi(x)-pi(x-h)-h/log x|² dx
        << X h²/(log X)² * (log log X/log X)²

para X^(1/6)<=h<=X. A dedução abaixo não é um enunciado atribuído a Zaccagnini.

Ponha A0=floor(N^(1/20)), a<=A0, X_a=N²/a², h_a=sqrt(N)/a² (h pode ser real), V_{n,a}(x)=W_n(a²x), e J_{n,a}=[n²/a²,(n+1)²/a²]. Temos h_a/(2X_a)^(1/6) >> N^(1/12), log X_a asymp log N, h_a>=1 e h_a=o(H_n/a²). Portanto a entrada é válida nos blocos [X_a,2X_a] e [2X_a,4X_a], uniformemente em a. Defina theta(x)=sum_{p<=x}log p e

    D_a(x)=theta(x)-theta(x-h_a)-h_a.

Na faixa x~X_a, log p=log x+O(h_a/X_a) para x-h_a<p<=x. A contagem trivial de inteiros <=h_a+1 dá

    D_a(x)=log x [pi(x)-pi(x-h_a)-h_a/log x]
             +O(h_a(h_a+1)/X_a).

A contribuição quadrática do erro é O(X_a h_a² ((h_a+1)/X_a)^2), absorvida. Consequentemente

    integral_{X_a}^{4X_a}|D_a(x)|² dx
        << X_a h_a² (L/log N)^2.

Escreva P_a(n)=sum_p log p V_{n,a}(p). Por Fubini (somas finitas na região compacta),

    (1/h_a) integral V_{n,a}(x)[theta(x)-theta(x-h_a)]dx
      = sum_p log p (1/h_a) integral_p^{p+h_a} V_{n,a}(x) dx.

O sinal do deslocamento é para a direita. A extensão por zero de w é Lipschitz; o limite de Lipschitz de V_{n,a} é O(a²/H_n). Apenas primos no intervalo J_{n,a} alargado à esquerda por h_a contribuem à diferença entre os dois lados e P_a. São O(N/a²) inteiros candidatos, de peso <=O(log N) cada. O erro da aproximação é O(h_a log N), uniformemente. Como integral V_{n,a}=H_n/a², resulta

    P_a(n)-H_n/a²
       = (1/h_a) integral_{J_{n,a}} V_{n,a}(x) D_a(x)dx
           + O(h_a log N).

Os interiores de J_{n,a} são disjuntos em n PARA CADA a fixo; integral V_{n,a}² << N/a². Cauchy-Schwarz em cada intervalo e soma sobre n fornecem

    sum_n |P_a(n)-H_n/a²|²
      << (N/a²) X_a (L/log N)^2 + N h_a² log² N
      << (N³/a^4) (L/log N)^2,

pois h_a²=N/a^4. Dividindo por H_n²>=4N²,

    ||P_a(n)/H_n-1/a²||_{l²(n)}
       << sqrt(N)/a² * L/log N.

Este ganho a^-2 é somável. NÃO aplicamos uma estimativa média a uma única janela nem selecionamos a janela por seu conteúdo de primos.

## 3. Cauda física, potências próprias e uniformidade em Q

Por desigualdade triangular em l²,

    U(n)=sum_{a<=A0}|P_a(n)/H_n-1/a²|,
    ||U||_{l²} << sqrt(N) L/log N.

Isto permite selecionar qualquer subconjunto de a, inclusive dependente de n, sem custo de união de eventos. Quando a<=A0 e Q<=n^(1/20), todos os primos p com V_{n,a}(p)>0 satisfazem p>n²/a²>=N^(19/10)>Q. Assim sua coprimalidade com Q é automática, embora (a,Q)=1 deva ser mantida.

Para m=p^k, k>=2, se k é par então a²m é quadrado e W_n=0. Para k ímpar>=3, p pertence a ((n/a)^(2/k),((n+1)/a)^(2/k)); este intervalo tem comprimento <=1 por concavidade e n>=a. Por a, o peso somado é O(log N loglog N), pois log p<=log(4N²)/k e k<=O(log N). Somar a<=A0 e dividir por H_n dá O(N^(-19/20) log N loglog N), uniformemente em Q. A mesma estimativa cobre as potências de primos excluídas por (m,Q)>1.

Para a>A0, use o argumento físico da Etapa 35, com Y=floor(n^(2/3)): até Y o número de representações a²m na janela é <=H_n sum_{a>A0}1/a²+Y; para a>Y fixe m<=((n+1)/(Y+1))²=O(N^(2/3)). O intervalo (n/sqrt m,(n+1)/sqrt m) tem comprimento <=1, logo há no máximo um a para cada m. Contamos representações, não apenas inteiros distintos. Multiplicando pelo limite O(log N) de Lambda(m) W_n(a²m), a cauda relativa é, uniformemente em TODOS n,Q,

    O((1/A0+N^(-1/3)) log N).

O resto do termo principal sum_{a>A0} a^-2<=1/A0. Defina e_N=O(N^(-1/20) log N+N^(-19/20) log N loglog N). Ele é menor que toda potência negativa de L para N grande. Agora

    |S_Q/H_n-1| <= U(n)+e_N,
    |R_Q/H_n-(C_Q-1)| <= U(n)+e_N,

uniformemente para Q<=n^(1/20); na segunda soma retire a=1. Portanto M_N<=U+e_N e sua energia é O(N (L/log N)^2). Chebyshev com limiar L^-2 dá exatamente a cardinalidade afirmada. O conjunto excepcional serve a todos os módulos, inclusive Q=1. Sem RH.

## 4. Consequência: contramodelo de paridade agora nas janelas físicas

Em n não excepcional, seja S(n)=sum_p W_n(p)log p. Temos S/H_n=1+O(L^-2), pelas potências próprias desprezíveis. Use a sequência aritmética global b(t)=1+lambda(t) em todo inteiro, de valores 0 ou 2, com peso zero em TODOS os primos. Não se cria uma janela real sem primos; é um modelo reponderado.

Para o A_Q original da Etapa 34, defina A_Q^+=sum_{(t,Q)=1} b(t) W_n(t) A(t). O dobramento da Etapa 35 implica exatamente

    A_Q^+=2 E_Q=2 A_Q-2(S_Q+R_Q).

Logo para cada Q fixo, a Etapa 34 e a nova estimativa dão, nas janelas não excepcionais,

    E_Q/H_n=C_Q+o_Q(1), A_Q^+/H_n=2 C_Q+o_Q(1).

O fator 2 C_Q é precisamente o termo principal original, INCLUINDO a contribuição macroscópica dos quadrados próprios. Não usamos a cota 4(C_Q-1) como se fosse uma igualdade.

Para os livres de quadrados, use F_Q das Etapas 42–45 e F_Q^+ com peso adicional b(t). A projeção ímpar de A só retém os primos. Todos os primos da janela são maiores que os Q considerados. Portanto a identidade exata

    F_Q^+/H_n-2 = 2(F_Q/H_n-2)-2(S/H_n-1)

vale para todos esses Q, simultaneamente. Fixe beta<1. Pela estimativa da Etapa 45(a), rho(Q)=phi(Q)/Q>>1/L para Q<=exp((log n)^beta), nas janelas não excepcionais,

    F_Q^+/H_n=2+O_beta(rho(Q)/sqrt L).

O erro de S/H_n é O(L^-2), menor que a menor escala rho(Q)/sqrt L. Analogamente, pela Etapa 45(b), para Q<=n^(1/20),

    F_Q^+/H_n=2+O(rho(Q)).

Estas são consequências das estimativas anteriores do projeto, ainda sujeitas à mesma revisão independente. Não afirmamos que os constantes implícitos sejam idênticos, apenas as ordens. Para z=n^c da Etapa 48, os primos também são retidos e a mesma identidade vale com F_z. Nas janelas não excepcionais, sua tolerância fatorial fixa e_K (incluindo o termo Dickman) é preservada até fator 2 no limsup ao longo desse conjunto, para cada K fixo. Não se toma K variável com n. Isto localiza a obstrução da Etapa 52: não é só o termo macroscópico em [N²,4N²], mas a família de somas centradas na mesma janela suavizada, para todos os módulos admissíveis em comum, em uma fração de janelas tendendo a 1.

Limite lógico: não demonstramos que b(t) preserve as estimativas em TODAS as janelas, precisamente as que interessam à conjectura; também não preservamos toda informação sobre os coeficientes da sequência original. Este é um contramodelo para a informação centrada em quase todas as janelas, não contraexemplo a Legendre ou demonstração de que a abordagem pontual seja impossível.

## 5. Comparação sob RH

A Etapa 32 prova, sob RH, para f=Lambda e o vetor unitário alpha_r=1_{r=a²}, a estimativa

    sum_n |sum_m Lambda(m) W_n(a²m)-H_n/a²|²
       <<_epsilon N^(2+epsilon)/a²,

pois a²<=N^(1/10)<2N. Aplicar desigualdade triangular em l² aos módulos dos erros normalizados por H_n, somar a<=A0 e usar sum 1/a=O(log N) dá energia O_epsilon(N^epsilon log² N). Não se escolhe um vetor dependente de n. Retirar as potências próprias e a cauda física custa o(L^-2) uniformemente (seção 3), inclusive quando a coprimalidade com Q varia. Para todo epsilon>0, aplique a cota com epsilon/2 e Chebyshev com limiar L^-2; os fatores log² N e L^4 são absorvidos. Resultado: o mesmo conjunto comum de boas janelas pode ser tomado com O_epsilon(N^epsilon) exceções sob RH.

Isto não fornece a desigualdade E_Q/H<2 em cada janela nem deduz Legendre de RH. O contraste quantitativo entre hipóteses está no tamanho do conjunto excepcional, não em sua eliminação. Para contexto externo, D. Bazzanella, Primes between consecutive squares, Arch. Math. 75 (2000), 29–34, DOI 10.1007/s000130050469, https://iris.polito.it/retrieve/handle/11583/1397858/44330 , fornece cotas de excepcionalidade para a massa de primos sem kernel entre quadrados; texto consultado e página 3 do preprint vista. Não reivindicamos melhorar o expoente de Bazzanella. Nosso uso do segundo momento trata simultaneamente os quadrados próprios e todos os módulos. A estimativa incondicional de excepcionalidade acima não é a melhor conhecida para S isoladamente.

## 6. Testes efetivamente executados e decisão

O corpo da função run do arquivo local_squarefold_parity_test.js foi executado em V8 nesta rodada; a representação textual da função é o código publicado. Não se alega execução separada em Node ou Lean. 4/4 grupos: 9310 inteiros com dobramento ímpar exato (logaritmos substituídos por pesos aditivos inteiros, corte d²<t exato); 475 identidades de janela em BigInt, incluindo F_Q^+=2(F_Q-S); 475 comparações com a enumeração independente dos quadrados próprios; 861 identidades de Fubini com integral polinomial racional exata; 762 limites de contagem de representações. O teste Fubini usa deslocamento físico inteiro B e h=B/a², que mantém todos os pontos de quebra inteiros na variável física. O experimento numérico adicional calcula R_Q e S_Q com logaritmos reais aproximados e kernel fixo, em 960 janelas disjuntas de quatro blocos. Não é uma verificação dos limites assintóticos.

|N|Q|média R_Q/H|RMS(R_Q/H-(C_Q-1))|máximo erro R_Q/H|RMS(S_Q/H-1)|
|---:|---:|---:|---:|---:|---:|
|64|1|0.61875561|0.09354266|0.22182894|0.14228921|
|64|30|0.04101207|0.03273799|0.06267205|0.14230459|
|64|210|0.02095165|0.02256524|0.04685032|0.14230459|
|128|1|0.63604428|0.08208897|0.21756327|0.10788118|
|128|30|0.04814110|0.02408582|0.07831867|0.10787829|
|128|210|0.02523630|0.01953036|0.05038569|0.10804841|
|256|1|0.63530144|0.06697454|0.20145509|0.09013779|
|256|30|0.04988820|0.02050957|0.06183042|0.09014315|
|256|210|0.02868185|0.01568150|0.04287645|0.09014315|
|512|1|0.63981365|0.04780184|0.15895479|0.06974620|
|512|30|0.05143784|0.01526153|0.04535294|0.06974617|
|512|210|0.02973708|0.01211796|0.04035499|0.06974275|

Os dados são de escala pequena, não estimam o tamanho das exceções assintóticas. O novo resultado é a norma comum e a transferência de quadrados próprios para as janelas reais, não a descoberta de uma cota pontual nova no pior caso. A próxima direção deve buscar estimativas que forcem o conjunto excepcional a ser vazio, ou informação aritmética que atue especificamente nas janelas excepcionais (por exemplo uma desigualdade de grandes desvios envolvendo o cofactor longo da Etapa 36). A mera troca de uma média por outra não basta; o contramodelo agora preserva a família de somas em quase todas as janelas. Sem revisão independente, novidade científica estabelecida, limiar efetivo ou certificação Lean.

Sem merge, PR, alteração de main, build remoto solicitado ou despesa externa. Commit [skip ci]. Publicação e conteúdo serão verificados por leitura. Legendre e RH permanecem em aberto.
