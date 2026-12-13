# Etapa 107 — Crivo graduado para âncoras de tamanho polinomial

13/12/2026. HEAD inicial 8af6d11c461115b6ec2afc80e39c94a9fe522bd2 (106), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas as etapas 99, 105, 106. Trabalhamos apenas no contraste S_w^* (um sinal), com o mesmo kernel, liberdade de quadrados e testemunhas ordenadas da 106. O resultado abaixo é uma dedução incondicional quanto a RH, a revisar independentemente; herda o lema recíproco de 105/106, não uma nova prova independente dele.

## 1. Resultado: passagem ao corte polinomial com erro controlado

Escreva S_{p,q}(n) para a parcela de S_w^* da etapa 106 associada ao par p<q, d=pq, H=2n+1, N<=n<2N. Existem constantes absolutas c0,C,b>0 tais que, para 0<c<=c0 fixo,

    limsup_{N -> infinito} sup_{N<=n<2N}
      (1/H) sum_{2<=p<q<=N^c} |S_{p,q}(n)| <= C exp(-b/c).       (1)

Em particular, para TODO corte Z(N)=N^{o(1)} (isto é, log Z/log N -> 0), a soma em módulo POR ÂNCORA é o(H), uniformemente nas janelas. Isso amplia 106, que usava Z=N^(1/(log log N)^2). Para c fixo pequeno obtemos erro constante pequeno, NÃO o(H). A cota também vale para seleções arbitrárias de pares. Não controla q>N^c0 nem dá limiar efetivo.

## 2. Crivo de Bonferroni por blocos de primos

Fixe eta=delta=10^(-4), D=floor N^delta. Tome c0<=eta/8, eventualmente menor conforme constantes absolutas abaixo. Para cada q<=N^c0, particione os primos <=q em blocos disjuntos B_j=(q^(2^(-j-1)),q^(2^(-j))], j>=0, até que o limite superior seja <2. Há J=O(1+log log N) blocos. Seja r_j o número de primos do bloco que dividem UV. Ponha

    k0=2 floor(eta log N/(8 log q)), k_j=k0+2j,
    P_j(r)=sum_{i=0}^{k_j} (-1)^i binom(r,i),
    A=prod_j P_j(r_j), I=prod_j 1_{r_j=0},
    B=sum_j binom(r_j,k_j) prod_{i!=j} P_i(r_i).

Por Bonferroni, 0<=P_j-1_{r_j=0}<=binom(r_j,k_j); por telescopagem de produtos de fatores não negativos,

    0<=A-I<=B.                                                (2)

Isso permite substituir I por A em uma soma assinada com erro em módulo majorado por uma soma positiva de B. Ao expandir A ou B, cada divisor quadrado-livre e dos primos pequenos tem no máximo k_j primos em B_j; coeficientes em módulo <=1 para A e <=J para B. Em particular,

    log e <= log q sum_j k_j 2^(-j)
          <= (2k0+4) log q <= (eta/2+4c0)log N <= eta log N.  (3)

A profundidade é crescente para os primos menores e o orçamento total é geométrico. Isso evita a explosão q^(O(log log N)) do truncamento único de 106.

## 3. Erro RELATIVO, não absoluto, do crivo

Considere a avaliação multiplicativa g(r)=2/r-1/r² para primos r, g(e)=prod_{r|e}g(r); equivale à esperança em Bernoullis independentes de parâmetros g(r). Isso é apenas uma álgebra dos termos principais da contagem de divisibilidades, não uma hipótese probabilística sobre inteiros na janela. Em cada B_j,

    V_j=prod_{r in B_j}(1-g(r)), M_j=sum_{r in B_j}g(r).

Por Mertens, M_j<=K, V_j>=v0>0, uniformemente em j,q, pois a razão dos logaritmos dos extremos é 2, e os blocos pequenos são finitos. Denote U_j=E P_j, T_j=E binom(r_j,k_j). Temos V_j<=U_j<=V_j+T_j, T_j<=K^k_j/k_j!. Portanto, por Stirling, reduzindo c0 para k0 suficientemente grande, T_j/V_j<=C1 exp(-2 k_j). Independência no modelo dos termos principais dá

    E B = sum_j T_j prod_{i!=j} U_i
        <= (prod_j V_j) (sum_j T_j/V_j) prod_j(1+T_j/V_j)
        << V(q) exp(-k0),

onde V(q)=prod_{r<=q}(1-1/r)^2 << 1/log² q. Como k0>=eta log N/(4 log q)-2, obtemos

    E B << V(q) exp(-b0 log N/log q), b0=eta/4.              (4)

O fator V(q) é crucial; um erro absoluto pequeno uniforme por par não bastaria para somar todos os pares.

## 4. Compatibilidade com a discrepância recíproca e quadrados

Use as camadas da 106: 0<=s<2log p e subintervalo (A0,B0] de largura h dentro da janela, V na banda congelada (n exp(s/2)/d,n exp(-s/2)). O comprimento logarítmico é log d-s. Trunque mu²(UV) pela soma sobre a<=D, a quadrado-livre e P^-(a)>q, como na 106; a cauda positiva é <=sum_{a>D,a²|UV}1. Mesmo somando todos os pares até N^c0 (no máximo N^(2c0)), a contagem de 106, por divisores quadrados pequenos e grandes, dá O(N^(1-delta+2c0+o(1))) após pesos, o(H). O truncamento é feito somente onde I=1. Ao substituir I por A no polinômio truncado, o erro em módulo é majorado por B sum_{a<=D,a²|UV,P^-(a)>q,sf(a)}1. Assim não se presume positividade do polinômio quadrático.

Expanda cada primo de a pelas cinco parcelas da identidade quadrática (4) de 106; para e use as três parcelas de 1_{r|UV}. Os primos de a e e são disjuntos. As divisibilidades l1,l2<=D² N^eta<=N^0.0003 e d<=N^(2c0), logo d l_i<=N^0.000325 (c0<=eta/8). Verificamos as hipóteses do argumento da seção 2 de 106: nas caixas X>=N/(O(d l2)) temos X>=N^0.9995 para N grande; X<=O(N/l2); F0=j T/(d l1 l2 X) entre N^0.999 e N^1.011 para 1<=j<=N^0.01; Y=X/b²>=N^0.979 para b<=N^0.01 (aqui b é o índice da convolução de Liouville, não a constante de (1)). Assim as mesmas contas tipo I/II e cauda de quadrados dão O(N^(0.99+o(1))) nas somas de fase, e o mesmo resto na contagem por pisos (3) de 106. Não se aplica a hipótese d=N^o(1) literalmente; as folgas numéricas são preservadas. O TNP para Möbius e lambda por convolução e Abel dá, na banda, soma lambda(v)/v <<_B (1+log d)/log^B N, para qualquer B fixo, pois os argumentos são >=N^0.999.

O número de termos expandidos por par é <= J sum_{a<=D}5^omega(a) sum_{e<=N^eta}3^omega(e) = N^(delta+eta+o(1)), contando multiplicidade; o fator J absorve as repetições no majorante B. Portanto todos os restos de discrepância, após somar pares e integrar camadas, custam N^(0.99+delta+eta+2c0+o(1))=o(H). A soma absoluta dos coeficientes com peso 1/(l1 l2) no principal ASSINADO continua limitada por

    sum_{a sf} prod_{r|a}(3/r²+2/r³) *
    prod_{r<=q}(1+2/r+1/r²) << log²(2q).

Logo a contribuição assinada do polinômio A, mesmo somando o módulo por par, é O_B(H log^(4-B) N (log log N)^2)+o(H)=o(H), escolhendo B>7. Para o erro POSITIVO de (2), preserve os sinais internos dos indicadores: as densidades quadráticas G(a)=prod_{r|a}(3/r²-2/r³) somam O(1); são multiplicativas e disjuntas de e. Assim o principal desse erro por camada/par é

    << h (log d-s)/d * V(q) exp(-b0 log N/log q).

Isso usa (4) e a avaliação exata dos principais da contagem sem sinal, não supõe distribuição dos indicadores reais independente.

## 5. Soma dos erros e alcance

Integre s: integral_0^{2log p}(log d-s) ds=2 log p log q. Integre também superníveis do kernel, altura <=15/8 e intervalos; h<=H. O erro total normalizado é

    << sum_{q<=N^c} sum_{p<q} log p log q/(pq log² q)
                   exp(-b0 log N/log q) + o(1)
    << sum_{q<=N^c} (1/q) exp(-b0 log N/log q) + o(1),

por sum_{p<q} log p/p << log q. Nos blocos N^(c/2^(j+1))<q<=N^(c/2^j), cada soma de 1/q é O(1) por Mertens (inclusive último bloco finito). Assim o limite superior é <<sum_{j>=0} exp(-b0 2^j/c)<<exp(-b0/c) para c<=c0. Isso prova (1), inclusive a soma dos módulos por par. Para qualquer Z=N^o(1) e qualquer c>0 fixo pequeno, eventualmente Z<=N^c; pela monotonicidade dessa soma de módulos, seu limsup é <=C exp(-b0/c), e deixar c tender a zero conclui o(H). Não se afirma economia arbitrariamente logarítmica para TODO Z=N^o(1).

## 6. Fontes, testes, limites

Fonte primária reconferida visualmente: Green–Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), pp. 1864 (1.1) e 1877 (Vaughan), https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf . Para Mertens, referência clássica adicional: Rosser–Schoenfeld, Approximate formulas for some functions of prime numbers, Illinois J. Math. 6 (1962), DOI https://doi.org/10.1215/ijm/1255631807 ; localizado o artigo e consultados trechos indexados, PDF integral não acessível nesta rodada. Os ingredientes de discrepância e segunda derivada são herdados da 106; não se alega prioridade para o crivo por blocos (método do tipo Brun).

Executado efetivamente o corpo de run() em V8 do arquivo graded_bonferroni_test.js; saída:
{
  "masks": 16384,
  "density": 16,
  "support": 4000,
  "witnesses": 6029,
  "windows": 486
}

Testes: máscaras de 12 primos, desigualdade pontual, fatoração exata das esperanças com BigInt, orçamento geométrico em ponto flutuante, janelas reais com âncoras pequenas, pesos quarticos inteiros e profundidades artificiais pequenas para tornar erros visíveis. Não testam o regime assintótico nem certificam o lema recíproco. Não houve revisão independente, execução Lean ou prova de originalidade.

Ganho: substituímos o corte subpolinomial específico pelo controle de todo corte N^o(1) e obtemos uma cota constante exponencialmente pequena em 1/c para âncoras polinomiais pequenas. O método ainda não dá cancelamento o(H) para c fixo, nem cobre os pares grandes. Não controla C_w (dois sinais), semiprimos, setores não livres de quadrados ou quadrados próprios R_Q. Não resolve E_Q/H<2, Legendre ou RH. Nenhum build remoto solicitado, merge ou PR upstream.
