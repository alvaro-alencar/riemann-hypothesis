# Etapa 83 — Norma quadrática relativa do orçamento ótimo de quadrados

12/12/2026. HEAD inicial 8ab28adfb30743ffa5280f8b01612074fbc0893f. Lidas 35, 38, 67, 81–82. A etapa 82 perdia um fator log N na união de exceções sobre primos pequenos. Substituímos a união por uma truncagem de pesos (cap) antes de usar Minkowski. Resultado incondicional, independente de RH e dos lemas internos 65/77. Não é cota pontual nova para E_Q.

## 1. Enunciado

Notação da etapa 82: X=n², H_n=2n+1, W_n(t)=30v²(1-v)² para v=(t-X)/H_n em (0,1), zero fora; R_Q=sum_{a>=2,(a,Q)=1} sum_{m>=1,(m,Q)=1} Lambda(m)W_n(a²m). C_Q=sum_{(a,Q)=1} a^-2. Fixe 0<delta<=10^-4, Q_*(n)=maior primorial <=n^delta, k(n)=número de seus fatores. Defina M(n)=min_{Q<=n^delta}R_Q(n)/H_n e S(n)=C_{Q_*(n)}-1. Para N<=n<2N, escreva L=log log N, T=log N. Provamos

    sum_{N<=n<2N} |M(n)/S(n)-1|² <<_delta N L²/T².           (1)

A mesma cota vale substituindo M(n) por R_{Q_*(n)}(n)/H_n. Em particular, para eta>0, o número de bases nas quais qualquer uma das duas razões difere de 1 por mais de eta é O_delta(N L²/(eta² T²)). Com eta=1/L, a exceção conjunta é O_delta(N L^4/T²), melhor que O_delta(N L^4/T) da etapa 82. Também se controla a magnitude da diferença entre a escolha do primorial e a otimização adaptativa, na mesma norma relativa. Não se afirma que Q_* minimize exatamente R_Q.

## 2. Entrada analítica e verificação de hipóteses

Usamos a estimativa individual (4) da etapa 82, com P_a(n)=sum_{p primo} log p W_n(a²p), A0=floor(N^(1/20)):

    || a² P_a(n)/H_n-1 ||_{l²(N<=n<2N)} << sqrt(N) L/T,
    1<=a<=A0.

A fonte primária foi reconferida visualmente: A. Zaccagnini, Primes in almost all short intervals, Acta Arith. 84 (1998), 225–244, teorema p.225, DOI 10.4064/aa-84-3-225-244. Original em https://matwbn.icm.edu.pl/ksiazki/aa/aa84/aa8432.pdf (abertura direta falhou nesta rodada, mas a cópia integral em https://pdfs.semanticscholar.org/b948/bb4b7f651170adb9ba42c038771847f13e54.pdf foi aberta e a primeira página conferida visualmente). Enunciado com epsilon(x)=0: J(x,h)<< xh²(log log x)^2/(log x)^4 para x^(1/6)<=h<=x. A transferência da seção 4 da etapa 82 usa x=N²/a², h=sqrt(N)/a², inclusive o bloco [2x,4x]: h/(2x)^(1/6)>>N^(1/12). Os suportes W_n(a²t) são disjuntos em n, e o kernel estendido por zero é Lipschitz O(a²/H_n); a troca de theta(t)-theta(t-h) pela soma ponderada sobre primos via Fubini custa O(h log N), pois só O(H_n/a²+h+1) inteiros podem entrar no suporte estendido. O erro quadrático normalizado é O(log² N) para a² P_a/H, absorvido em N L²/T². Nenhuma nova hipótese de distribuição pontual de primos.

## 3. Cota inferior uniforme sem união de exceções

Ponha k0=k(N), p0=p_{k0}, S0=S(N). Pelo TNP e a etapa 82, p0~delta log N e S(n)~S0~1/(p0 log p0) uniformemente no bloco. Para primos a<=A0 defina pesos FIXOS no bloco

    b_a=min(a^-2,p0^-2),
    e_a(n)=|a²P_a(n)/H_n-1|.

Para x>=0 e 0<=b<=a^-2, a^-2 x >= b(1-|x-1|): se x<=1 o lado direito é bx, se x>=1 não excede b. Logo P_a/H_n>=b_a-b_a e_a. A soma dos b_a é O(S0): os k0 primeiros contribuem k0/p0²~1/(p0 log p0), e o resto não excede a cauda de recíprocos quadrados de primos, ~1/(p0 log p0). A desigualdade triangular em l² fornece

    ||D(n)||_2 << sqrt(N) S0 L/T,
    D(n)=sum_{a primo<=A0} b_a e_a(n).

Para qualquer Q admissível, todos os primos p em P_a com a<=A0 são >n²/A0²>Q. Assim R_Q/H inclui integralmente P_a/H para a primo que não divide Q. Como Q tem no máximo k(n) fatores distintos, e b_a é não crescente, retirar os k(n) primeiros maximiza a massa retirada. Como k(n)>=k0 e p_{k(n)}<A0 eventualmente, todos os pesos remanescentes são exatamente a^-2. Segue, simultaneamente para TODOS os Q e para cada n,

    R_Q/H_n >= sum_{p_{k(n)}<a<=A0, a primo} a^-2 - D(n).

Importante: a saturação é só dos pesos de comparação e do custo de erro, não uma alteração de R_Q. Não se pressupõe que Q seja fixo antes de observar a janela. A diferença entre a soma de primos à direita e S(n) é O(S0²+1/A0): se U=sum_{p>p_k}p^-2, log C_{Q_*}=U+O(U²) por expansão do produto e sum p^-4<=U², então C_{Q_*}-1=U+O(U²); a cauda acima de A0 custa <=O(1/A0). Temos S0²+1/A0=O_delta(S0 L/T). Assim

    ||(S(n)-M(n))_+||_2 <<_delta sqrt(N) S0 L/T.

Em particular o mesmo controle vale para o supremo sobre Q das deficiências positivas relativamente ao piso ótimo. É unilateral: não aproxima R_Q por S(n) para todo Q.

## 4. Cota superior e conclusão

Seja Q0=Q_*(N). Para a<=A0, todos os primos em P_a são >Q_*(n), e Q0 divide Q_*(n). Pela estimativa individual e Minkowski,

    ||sum_{2<=a<=A0,(a,Q0)=1}|P_a/H_n-a^-2|||_2
       << sqrt(N) S0 L/T.

As potências próprias m=p^e, e>=2, para a<=A0 custam O(A0 log² n), pela contagem de no máximo uma base por expoente e por a. A cauda a>A0 custa O((H_n/A0+n^(2/3))log n) pela contagem da etapa 82 (até n^(2/3) some H_n/a²+1; acima fixe m e há no máximo um a por m). Dividir por H_n dá erro uniforme o(S0 L/T); a cauda de a^-2 também é o(S0 L/T). Logo ||R_{Q_*}/H_n-S(n)||_2<<sqrt(N) S0 L/T. Como M<=R_{Q_*}/H_n, essa é também cota para ||(M-S)_+||_2. Juntando a seção 3 e dividindo por S(n)~S0 uniformemente prova (1). Chebyshev e a união apenas das duas razões, não dos primos nem dos módulos, dão a exceção conjunta. A diferença não negativa R_{Q_*}/H_n-M tem norma relativa O(sqrt(N)L/T) pela desigualdade triangular.

## 5. Testes e alcance

O corpo de run em capped_square_budget_test.js foi executado em V8 nesta rodada (duas execuções iguais); saída {"cases":324,"localChecks":3240,"subsetChecks":384507,"optimalChecks":1134,"physicalWindows":41,"syntheticVectors":40}. Para dez primos até 29, cap no índice k0=1..4, orçamento k=k0..5, enumeramos todos os subconjuntos de tamanho <=k, verificando em BigInt a desigualdade de deficiência e a minimização exata da cauda capada. As 41 janelas n=40,45,...,240 usam crivo até 241² e o numerador inteiro do kernel, com log p substituído por p%13+1 (peso positivo), e denominador H^5 para P_a/H. Os 40 vetores sintéticos incluem déficits e excedentes; os parâmetros de cardinalidade não simulam o orçamento n^delta em escala assintótica. Os testes não certificam Zaccagnini nem as assíntotas. Não houve execução Node separada, formalização Lean, originalidade estabelecida ou revisão independente.

Decisão metodológica: fechar a perda artificial de união na etapa 82 por saturação de pesos, não por uma hipótese mais forte de distribuição. A cota pontual de R_{Q_*} da etapa 82 permanece a mesma; uma janela excepcional pode ainda conter uma lacuna. A desigualdade global pontual de E_Q/H<2 com margem fixa permanece aberta, e a presente prova não se transfere automaticamente a E_Q, que é assinado. Próxima direção: voltar à obstrução de paridade, pois reduzir mais a exceção de quadrados não resolve Legendre. Legendre e RH não demonstradas. Sem merge, PR upstream, force, build remoto solicitado ou despesa externa.
