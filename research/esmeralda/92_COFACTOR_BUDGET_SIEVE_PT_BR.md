# Etapa 92 — Nível de crivo adaptado ao comprimento real do cofator

12/12/2026. HEAD inicial c4ef6f464c439c685c54eedce05c8dd635b31ec5 (91), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 51,84,88,90,91. Melhoramos a família inteira de majorantes da 91 preservando o mesmo controle de erro uniforme, inclusive com z variável e setores crescentes (ell fixo). Não usa RH, 65/77. O argumento reutiliza as cotas combinatórias anteriores e o crivo explicitamente derivado em 84. Sem reivindicação de prioridade.

## 1. Cota finita e orçamento de erro

Conserve X=n²,H=2n+1,N=n+1,W(t)=30v²(1-v)², v=(t-X)/H dentro da janela e zero fora. Para t livre de quadrados com 2m fatores ordenados p_i, m>=2, A(t)=sum_{h|t}lambda(h)(log t-2log h)_+. Seja Z(t)=|A(t)| ou, se m>=3, O(t)=((-1)^m A(t))_+. Respectivamente K=2 binom(2m-2,m-1) ou 4 binom(2m-3,m-3), pelas etapas 49/84 e 90. Fixe 1<=ell<=m-1. A etapa 91 dá pelo menos B_(m,ell)=binom(2m-ell-1,m-1-ell) divisores d de m-1 fatores, contendo os primeiros ell, com dq<=sqrt(t)<N, q=p_ell e P^-(t/d)>q. Assim Z(t)<=K log p_1/B_(m,ell) vezes a quantidade de testemunhas. Recorde a prova: dois subconjuntos disjuntos de m-1-ell índices não ancorados deixam ell+2 índices, cada qual >=q, enquanto o produto das ell âncoras <=q^ell. Logo os produtos dos dois divisores são <=t/q²; EKR exclui duas escolhas ruins disjuntas e fornece a multiplicidade. Para ell=m-1 há a única testemunha prefixo.

Para cada d admissível, ponha R=N/d>=q, e para alpha em (0,1/2) fixo escolha

    Y=min(q,R^alpha), D=floor(Y).                           (1)

Em 91 escolhia-se apenas D_old=floor(q^alpha). Agora D>=D_old, D<=q, e D²<=R^(2alpha). A condição de crivo no complemento permanece válida. Seja M_Z(m;n,z,Q) a soma W(t)Z(t) na janela com P^-(t)>z, (t,Q)=1. Por contagem de testemunhas, relaxando condições apenas nas parcelas não negativas, e a forma de Selberg da etapa 84,

    M_Z/H <= (K/B_(m,ell)) sum_d (log p_1)/(d G(D))
                + O((K/B_(m,ell))/H sum_d log p_1 D²),
    G(D)=sum_{e<=D}mu²(e)/phi(e)=log D+O(1),

onde d percorre livres de quadrados de m-1 primos todos >z com dq<=N, q seu ell-ésimo fator. A integração dos superníveis intervalares de W conserva H no termo principal; o resto tem constante absoluta. A normalização de G e pesos de módulo <=1 são demonstradas em 84. A nova escolha não exige hipótese sobre distribuição de primos em janelas curtas.

Controle do erro: agrupe agora por R em [P,2P), P=2^j z, em vez de agrupar por q. Há no máximo N/P inteiros d, pois d=N/R<=N/P; log p_1<=log q<=log R<=log(2P). Portanto a contribuição de cada faixa ao resto antes de dividir por H é O(N P^(2alpha-1) log(2P)). A soma geométrica converge. Como log Y>=alpha log q>=alpha log z, G(floor Y)=log Y+O(1) e positividade de G implicam 1/G(D)<=[1+C_alpha/log z]/log Y (aumente C_alpha para z pequeno). Obtemos a cota pontual

    M_Z/H <= (K/B_(m,ell)) [1+O_alpha(1/log z)]
           * sum_d log p_1 / [d min(log q, alpha log(N/d))]
         + O_alpha((K/B_(m,ell)) z^(2alpha-1) log(2z)).       (2)

Os O do majorante podem ser tomados positivos. O termo principal em (2) não excede o da etapa 91 com o mesmo alpha porque min(log q,alpha log R)>=alpha log q; a estimativa com G(D) exato também melhora por monotonicidade. Para ell fixo, K/B_(m,ell) é uniformemente limitado em m>=ell+1, como provado em 91. Cada d determina m e q unicamente; logo o argumento soma sobre qualquer coleção de setores, inclusive variável, com um único erro O_(alpha,ell)(z^(2alpha-1)log(2z)). Não se promete uniformidade em ell crescente. Esta é uma mudança real do nível, não uma reformulação da integral anterior.

## 2. Limite geométrico estritamente melhor

Fixe rho>0, m,ell e z=n^rho. Escreva u_i=log p_i/log n, s=sum_{i=1}^{m-1}u_i. Denote D_rho={rho<=u_1<=...<=u_(m-1), s+u_ell<=1}. A medida de recíprocos de primos converge fracamente para du/u em compactos positivos. Para evitar depender de um aparente erro tipográfico na eq.(1.4) do fac-símile de Selberg, basta usar o seu PNT, eq.(1.1), theta(x)~x: por soma parcial de theta com f(x)=1/(x log x), para 0<a<b fixos a massa de n^a<p<=n^b tende a log(b/a). De fato os termos de fronteira são O(1/log n) e o erro relativo de theta é uniformemente o(1) para x>=n^a. A integral principal é log(b/a)+o(1). Nenhuma estimativa pontual em intervalos de comprimento sqrt(x) entra.

Produtos de medidas, diagonais de primos repetidos de massa o(1), e fronteiras lineares de medida zero justificam o limite da soma em (2), com log N/log n->1 tratado por sanduíche. Os denominadores são limitados abaixo por alpha rho na região, permitindo estender continuamente o integrando a uma pequena vizinhança da fronteira. Primeiro n->infinito, depois alpha sobe a 1/2 (convergência dominada no compacto). Assim

    limsup sup_Q M_Z/H <= (K/B_(m,ell)) I_(m,ell)(rho),
    I_(m,ell)= integral_{D_rho} u_1/min(u_ell,(1-s)/2) prod_i du_i/u_i.   (3)

Em 91 a mesma constante multiplicava 2J, J=integral_{D_rho}(u_1/u_ell)prod_i du_i/u_i. Temos J<=I<=2J porque s+u_ell<=1. Se 0<rho<1/m, a região tem interior não vazio, onde s+u_ell<1 implica min(u_ell,(1-s)/2)>u_ell/2: logo I<2J estritamente. Para rho>=1/m as integrais são zero. Não se afirma melhoria uniforme em proporção quando rho se aproxima de 1/m.

## 3. Economia assintótica de fator dois em baixa rugosidade

Se todas as coordenadas são <=b=1/(m+1), então s+2u_ell<=1 e o integrando de I coincide com J. Denote J_box a integral de J no subdomínio rho<=u_1<=...<=u_(m-1)<=b (zero se rho>=b). Logo

    J <= I <= 2J-J_box.                                      (4)

Para rho<b, com k=m-ell, L=log(b/rho), a dedução de 91 por integrar primeiro as ell-1 coordenadas menores dá

    J_box = integral_0^L F_ell(v)(L-v)^(k-1)/(k-1)! dv,
    F_1(v)=1, F_ell(v)=1-exp(-v)sum_{j=0}^{ell-2}v^j/j! (ell>=2).

A integral de 1-F_ell em [0,infinito) é ell-1, logo J_box=L^k/k!+O_(m,ell)((1+L)^(k-1)). A mesma expansão para J foi provada em 91 pelo sanduíche com caixa superior de lado 1 e inferior de lado 1/m. Por (4),

    I_(m,ell)(rho)=log(1/rho)^k/k!+O_(m,ell)((1+log(1/rho))^(k-1)),
    I_(m,ell)/(2J_(m,ell)) -> 1/2  quando rho->0.             (5)

Este é um ganho na constante principal do MAJORANTE da etapa 91, não uma afirmação de que a massa verdadeira foi dividida por dois. Para ell=m-1 permanece o crescimento linear no log, agora com metade do coeficiente principal anterior. A cota da etapa 51 pode continuar superior a ambas quando combinada com cortes, e não há licença para trocar o limite em rho com n ou m crescente. A desigualdade finita (2) não tem essa restrição em rho.

## 4. Exemplo explícito: setor seis

Para m=3,ell=2,Z=|A|, K=12,B=1, a etapa 91 obteve J=log(4/[27 rho (1-rho)^2]). Para rho<1/4,

    J_box= integral_rho^(1/4)(v-rho)/v² dv
         = log(1/(4rho))+4rho-1.

Logo limsup sup_Q M_|A|/H <=12(2J-J_box), uma expressão fechada rigorosa. Em rho=1/10, é 12[2log(4000/2187)-log(5/2)+3/5], aproximadamente 10.694838 (antes aproximadamente 14.490327). A diferença é estritamente positiva porque log(5/2)-3/5=integral_(1/10)^(1/4)(v-1/10)/v² dv>0. O próprio I pode ser integrado numericamente com uma dimensão: para v em [rho,(1-rho)/2], U=min(v,1-2v), C=min(U,max(rho,1-3v)), o integrando após integrar u_1 é

    (C-rho)/v² + (2/v)log((1-C-v)/(1-U-v)).

Em rho=1/10, a quadratura dá aproximadamente 8.444621 para 12I, sem certificação intervalar. O resultado demonstrado é (3) e (4), não o arredondamento da quadratura. A cota continua muito acima do limiar 2 e controla uma parcela absoluta, não E_Q total. Não reivindicamos que este valor seja melhor que todos os majorantes anteriores em rho=1/10.

## 5. Fontes, testes e limites

Fontes primárias abertas e conferidas por imagem nesta rodada: P. Erdős, C. Ko, R. Rado, Intersection theorems for systems of finite sets, QJM 12 (1961), 313–320, Teorema 1 p.313, https://www.renyi.hu/~p_erdos/1961-07.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), 305–313, eq.(1.1) p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A eq.(1.4) parece imprimir x no denominador, em vez de p; não a usamos. A referência secundária de Harper, https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes0.pdf#page=4 , enuncia a fórmula correta de Mertens; a nova prova usa diretamente o PNT. A seleção de nível e a dedução das integrais são nossas, não atribuídas às fontes.

O corpo run de cofactor_budget_sieve_test.js foi efetivamente executado no ambiente V8 antes da publicação da mesma representação textual. Saída:
{
  "levels": 13200,
  "strict": 9259,
  "full": 853,
  "physical": 1200,
  "budgets": 21,
  "grid": 4725,
  "half": 3115,
  "sieveCases": 100,
  "sievePoints": 13702,
  "diagonals": 100,
  "integrals": [
    {
      "rho": 0.001,
      "old": 120.00513059435679,
      "newQuadrature": 61.68576898081949,
      "formulaBound": 65.69959958000985
    },
    {
      "rho": 0.01,
      "old": 65.17748046745574,
      "newQuadrature": 34.23001085929091,
      "formulaBound": 38.07097056903733
    },
    {
      "rho": 0.05,
      "old": 28.530632578671685,
      "newQuadrature": 15.715403848641424,
      "formulaBound": 18.81737762946248
    },
    {
      "rho": 0.1,
      "old": 14.490326866206232,
      "newQuadrature": 8.444620640032346,
      "formulaBound": 10.694838083716373
    },
    {
      "rho": 0.2,
      "old": 3.5083802442739502,
      "newQuadrature": 2.4076602589505036,
      "formulaBound": 3.230657628503433
    },
    {
      "rho": 0.24,
      "old": 1.5947410118214669,
      "newQuadrature": 1.2130689181021794,
      "formulaBound": 1.5848770775784042
    },
    {
      "rho": 0.26,
      "old": 0.9537918876003348,
      "newQuadrature": 0.7693110404398269,
      "formulaBound": 0.9537918876003348
    },
    {
      "rho": 0.3,
      "old": 0.1867244956550998,
      "newQuadrature": 0.1692229166414045,
      "formulaBound": 0.1867244956550998
    }
  ]
}

Os níveis com alpha=1/3 são calculados e comparados exatamente por BigInt, inclusive prefixos de produtos de primos físicos. A diagonal e as cotas de intervalos do crivo são verificadas com denominadores comuns inteiros; a contagem de inteiros rugosos é direta e os primos até o maior q testado são enumerados explicitamente. Os testes de orçamento diádico usam ponto flutuante. A comparação de integrandos em grade inteira é exata, e a quadratura de Simpson é apenas diagnóstico numérico. Houve ainda uma execução exploratória separada antes do teste publicado; os números acima se referem somente ao código publicado. Não se alega certificação de limites analíticos, Lean ou execução Node separada.

Decisão: aumentar o nível usando o comprimento real disponível do cofator, sem alterar as constantes ótimas do coeficiente nem acumular restos por setor. O ganho rigoroso é a melhoria estrita de toda a família geométrica da 91 e fator dois no coeficiente logarítmico principal quando rho->0 após n->infinito. Não resolve a compensação assinada, os semiprimos, os quadrados próprios ou E_Q/H<2 com margem fixa. Falta revisão independente, limiar efetivo e verificação de originalidade. Legendre e RH continuam em aberto. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
