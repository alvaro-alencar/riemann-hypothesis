# Etapa 91 — Crivo multiancorado: peso do menor fator e nível do fator de ordem superior

12/12/2026. HEAD inicial confirmado 8ceba6e48c540fa3e833f14b7a9a941a3f219d5a (90), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Lidas 49–51 e 84–90, em particular a constante unilateral ótima de 90. Em vez de tentar reduzir uma constante já ótima no modelo de pesos, alteramos as testemunhas do crivo. A dedução é incondicional quanto a RH, independente de 65/77; reutiliza as desigualdades elementares 49/84/90 e o crivo explícito de 84. Não é prova de Legendre/RH ou alegação de prioridade.

## 1. Lema de testemunhas com múltiplas âncoras

Sejam t livre de quadrados com 2m fatores p_1<...<p_(2m), m>=2, e 1<=ell<=m-1. Fixe P_ell=p_1...p_ell, q=p_ell, N=2m-ell, k=m-1-ell. Considere todos os divisores d_U=P_ell prod_{i in U}p_i, U subconjunto de cardinalidade k dos N índices posteriores a ell. Chame bom se d_U q<=sqrt(t).

Se k=0, d=P_ell (ell=m-1), e d q²<=q^(m+1)<=t/d, portanto há um bom divisor. Se k>=1, dois subconjuntos disjuntos U,V deixam ell+2 índices posteriores não escolhidos; assim

    d_U d_V = t P_ell/(produto dos ell+2 primos restantes)
            <= t q^ell/q^(ell+2)=t/q².

Dois subconjuntos ruins não podem ser disjuntos. Erdős–Ko–Rado, N>=2k, implica que há no máximo binom(N-1,k-1) ruins. Logo, em TODOS os casos, há pelo menos

    B_(m,ell)=binom(2m-ell-1,m-1-ell)

bons divisores. Cada um tem m-1 fatores; seu ell-ésimo menor fator é q, seu menor é p_1, e todos os fatores de t/d excedem q porque todos os primeiros ell estão em d. Essa última propriedade é essencial: não basta simplesmente escolher um fator de d maior que p_1 e usar seu logaritmo no crivo sem garantir a rugosidade do complemento. Para ell=1 recuperamos exatamente o número de testemunhas da Etapa 85. Para ell=m-1 a prova independe de EKR.

Defina A(t)=sum_{h|t} lambda(h)(log t-2log h)_+; O(t)=((-1)^m A(t))_+. As constantes das Etapas 49/84 e 90 são

    K_abs(m)=2 binom(2m-2,m-1),
    K_opp(m)=4 binom(2m-3,m-3), m>=3.

Escreva Z(t)=|A(t)| ou O(t), K=K_abs ou K_opp respectivamente. Então a desigualdade física exata é

    Z(t)<= (K/B_(m,ell)) log p_1 * #{d_U bons}.             (1)

Ela não reduz a constante universal K; altera o custo de contabilização das testemunhas.

## 2. Crivo adaptado a q e cota pontual finita

Conserve X=n²,H=2n+1,B=(n+1)²,W(t)=30v²(1-v)² com v=(t-X)/H dentro da janela e zero fora. M_Z(m;n,z,Q) é a soma W(t) Z(t) para t na janela, livre de quadrados com 2m fatores, P^-(t)>z e (t,Q)=1. Escreva

    S_(m,ell)(n,z)= sum_{d=p_1...p_(m-1), z<p_1<...<p_(m-1), d p_ell<=n+1}
                         (log p_1/log p_ell)/d.

Para alpha fixo em (0,1/2), n,z>=2, afirmamos

    M_Z/H <= (K/B_(m,ell)) [1/alpha+O_alpha(1/log z)] S_(m,ell)
       + O_alpha((K/B_(m,ell)) z^(2alpha-1) log(2z)).          (2)

O primeiro O pode ser tomado positivo. A desigualdade é uniforme em Q (sem restrição de tamanho); não é preciso invocar a distribuição de primos da janela.

Prova: por (1), conte cada termo pelos bons divisores, retire (t,Q)=1 e as condições excedentes sobre o cofator apenas em majorante não negativa. Para cada d, escolha D=floor(q^alpha). O crivo quadrático explicitamente derivado na Etapa 84, com |lambda_e^sieve|<=1, suporte e<=D e G(D)=sum_{e<=D}mu²(e)/phi(e)=log D+O(1), fornece

    sum_{v:P^-(v)>q} W(dv)<= H/[d G(D)]+O(D²).

A integração dos superníveis de W (intervalares) conserva integral w=1, logo não há fator ||w||_infty no termo principal. A normalização G(D) decorre da convolução de 1/j com coeficientes locais 1+p^(-s)/(p(p-1))-p^(-2s)/(p(p-1)); módulos ponderados por 1+log j somáveis, produto assinado em s=0 igual a 1. Assim log q/G(D)<=1/alpha+C_alpha/log z. A presença do quociente log p_1/log q é o ganho, perdido se ambos forem substituídos por log p_1.

Para q em [P,2P), d<=(n+1)/P, e cada d determina seus fatores, m e, fixado ell, q de maneira única. O erro somado com log p_1<=log q é O_alpha((n+1)P^(2alpha-1)log(2P)). Somar P=2^j z converge para alpha<1/2, provando (2). Para ell fixo, K_abs/B_(m,ell) é limitado uniformemente em m>=ell+1: seu valor é 2m(2m-2)_(ell-1)/(m-1)_ell, com (x)_j fatorial descendente, tendendo a 2^ell. Para K_opp<=K_abs o mesmo vale. Portanto pode-se somar (2) sobre qualquer coleção de m com ell fixo, conservando um único erro O_(alpha,ell)(z^(2alpha-1)log(2z)), pelo fato de que d determina m. Não se reivindica constante uniforme quando ell cresce.

Uma versão discreta: da estimativa clássica sum_{p<=x} log p/p<=C log x, as ell-1 somas internas aninhadas (p_1<...<p_(ell-1)<p_ell) de log p_1/[p_1...p_(ell-1) log p_ell] são <=C^(ell-1). Basta aplicar sucessivamente a estimativa ponderada ao menor primo ainda presente. Logo

    S_(m,ell)<= C^(ell-1) L_z^(m-ell)/(m-ell)!,
    L_z=sum_{z<p<=n+1}1/p.

Isto fornece uma segunda família de cotas finitas, válida inclusive para z móvel. Para m muito grande, a antiga cauda fatorial pode ser melhor, pois perder um fatorial pode ser desfavorável. Tomar o mínimo, não substituir indiscriminadamente a Etapa 84.

## 3. Limite geométrico e economia em baixa rugosidade

Fixe m,ell e rho>0, z=n^rho. A convergência fraca de sum (1/p) delta_(log p/log n) em compactos positivos para du/u, por soma parcial da eq. (1.4) de Selberg (1949), dá

    S_(m,ell)(n,n^rho) -> J_(m,ell)(rho)
      = integral_{rho<=u_1<=...<=u_(m-1), sum u_i+u_ell<=1}
                      (u_1/u_ell) prod_{i=1}^{m-1} du_i/u_i.

Os produtos das medidas convergem, fronteiras lineares têm medida nula, e a diagonal de primos repetidos tem massa o(1) em rho fixo. A restrição log(n+1)/log n é tratada por sanduíche. Para rho>=1/m, a integral é zero. Primeiro n->infinito para alpha fixo, depois alpha sobe a 1/2. Assim

    limsup_{n->infinito} sup_Q M_Z/H
       <= 2 K/B_(m,ell) J_(m,ell)(rho).                       (3)

Para ell=1 a integral recupera J_m da Etapa 85; para K_opp o fator 2K/B é exatamente 4(m-2)/(m-1) da Etapa 90.

Novo resultado: para m,ell fixos, rho descendo a zero (DEPOIS do limsup em n),

    J_(m,ell)(rho) =
       log(1/rho)^(m-ell)/(m-ell)!
       + O_(m,ell)((1+log(1/rho))^(m-ell-1)).                 (4)

Prova para ell>=2: fixe v=u_ell, e ignore a restrição de produto temporariamente. As ell-1 coordenadas anteriores dão a integral

    F_ell(log(v/rho)) =
       integral_{rho/v<=x_1<=...<=x_(ell-1)<=1}
                      x_1 prod dx_i/x_i
       = 1-exp(-s) sum_{j=0}^{ell-2} s^j/j!, s=log(v/rho).

De fato, integre x_1 primeiro como parâmetro e os ell-2 restantes por simetria, depois faça x_1=exp(-t); obtém-se integral_0^s exp(-t)t^(ell-2)/(ell-2)! dt. Em particular 0<=F<=1 e integral_0^infinito(1-F_ell(s))ds=ell-1. Para ell=1 use F_1=1. Para majorar J, permita todas as coordenadas <=1, obtendo no máximo log(1/rho)^(m-ell)/(m-ell)!. Para minorar apenas a INTEGRAL MAJORANTE J (não a massa física), restrinja todas as coordenadas <=1/m; a condição sum+u_ell<=1 é automática. Com L=log(1/(m rho)), k'=m-ell>=1, a integral restrita é

    integral_0^L F_ell(s) (L-s)^(k'-1)/(k'-1)! ds
        = L^k'/k'! + O_(ell,k')((1+L)^(k'-1)).

A última igualdade usa a integral finita de 1-F. A diferença L versus log(1/rho) é constante para m fixo. Isto prova (4). Nenhum limite em rho é trocado com o limite em n.

Escolhendo ell=m-1, B=1, obtemos

    limsup sup_Q M_Z(m;n,n^rho,Q)/H
          <= 2K J_(m,m-1)(rho)
          <= 2K log(1/(2rho)), 0<rho<1/m.                   (5)

A última desigualdade segue de u_(m-1)<=1/2 e F<=1. Para o setor SEIS (incluindo sua parte positiva), a escolha ell=2 dá J_(3,2)=integral de du dv/v² em rho<=u<=v, u+2v<=1. Separar v em [rho,1/3] e [1/3,(1-rho)/2] fornece a expressão exata

    J_(3,2)(rho)= log(4/[27 rho (1-rho)²]), 0<rho<1/3.

Portanto

    limsup sup_Q M_|A|(3;n,n^rho,Q)/H
         <= 24 log(4/[27 rho(1-rho)²]).

Para o setor OITO, a parte positiva é O(t) e K=20, logo (5) dá a majorante 40 log(1/(2rho)); o limite anterior da etapa 90 era (8/3) J_(4,1), de ordem log³(1/rho). Em geral a família direta anterior de 85/90 cresce como log^(m-1)(1/rho), a nova como log(1/rho) para cada setor fixo, inclusive os de sinal predominante positivo. A vantagem é assintótica em rho pequeno; o fator K cresce com m, e a opção ell=m-1 pode ser pior em rho moderado ou para muitos fatores. Comparação rigorosa das ordens dos MAJORANTES, não de massas reais. Em particular não se afirma superar toda combinação com a Etapa 51, que permite cortar a fronteira de p_min pequeno e já produz cotas globais para cada setor fixo. O resultado não estabelece limiar E_Q/H<2.

## 4. Verificações e fontes

Fontes primárias consultadas visualmente nesta rodada: P. Erdős, C. Ko, R. Rado, Intersection theorems for systems of finite sets, QJM 12 (1961), 313–320, Teorema 1, p.313, https://www.renyi.hu/~p_erdos/1961-07.pdf ; A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), 305–313, eq.(1.4), p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . As cadeias simétricas e as constantes de coeficiente foram relidas nas Etapas 49,84,90, com referência bibliográfica a de Bruijn–Tengbergen–Kruyswijk (1951). A nova geometria das testemunhas e as integrais são deduzidas aqui, não atribuídas a esses artigos.

O corpo run de multianchor_sieve_test.js foi efetivamente executado em V8 nesta rodada, antes de publicar a mesma representação textual. Saída:
{
  "vectors": 850,
  "anchorCases": 2550,
  "witnessChecks": 110500,
  "disjointChecks": 172331,
  "weightTerms": 1089760,
  "physicalVectors": 185,
  "physicalWitnesses": 24050,
  "physicalTerms": 201872,
  "exactWindows": 8,
  "windowIntegers": 65280,
  "windowCases": 8769,
  "aggregateChecks": 42,
  "integralChecks": 7,
  "maxIntegralError": 7.615528652138437e-9,
  "comparisons": [
    {
      "m": 3,
      "rho": 1e-12,
      "oldAbsLower": 2111.906154530663,
      "newAbsUpper": 646.5089744488465,
      "oldOppLower": 703.9687181768877,
      "newOppUpper": 215.50299148294883
    },
    {
      "m": 4,
      "rho": 1e-12,
      "oldAbsLower": 16068.437358328601,
      "newAbsUpper": 2155.0299148294885,
      "oldOppLower": 8034.218679164301,
      "newOppUpper": 1077.5149574147442
    },
    {
      "m": 5,
      "rho": 1e-12,
      "oldAbsLower": 95519.8491687004,
      "newAbsUpper": 7542.604701903209,
      "oldOppLower": 57311.909501220245,
      "newOppUpper": 4525.562821141925
    },
    {
      "m": 6,
      "rho": 1e-12,
      "oldAbsLower": 460744.8497238238,
      "newAbsUpper": 27153.376926851553,
      "oldOppLower": 307163.23314921587,
      "newOppUpper": 18102.2512845677
    }
  ]
}

Os testes de vetores inteiros e disjunção usam inteiros exatos. Nas configurações físicas os produtos, razões exp(A) e a condição d²q²<=t são verificados por BigInt. As oito janelas testam a cobertura e a relaxação agregadas em BigInt usando pesos aditivos substitutos p_i em vez de log p_i e numeradores inteiros do kernel. A integral explícita de seis fatores foi comparada com quadratura de Simpson em ponto flutuante; não se confunde essa comparação com certificação da identidade, cuja demonstração é analítica. A tabela comparisons contém limites inferiores para os majorantes antigos (restrição integral a todas as coordenadas <=1/m) e superiores para os novos; os valores numéricos são diagnósticos em ponto flutuante. Nenhum teste certifica assíntotas, distribuição de primos em intervalos curtos ou Lean; não houve execução separada em Node.

## 5. Decisão e limites

O ganho é uma nova família de majorantes aritméticas em todas as rugosidades e para todos os setores pares fixos, com economia de potências logarítmicas nas cotas diretas em baixa rugosidade. Não há cota global decisiva do resíduo assinado, melhoria dos quadrados próprios, originalidade estabelecida, revisão independente ou limiar efetivo. As constantes crescem com o número de âncoras; não somar o limite (5) indiscriminadamente sobre setores crescentes. É preciso explorar informação adicional de sinal e distribuição para combinar os setores, em particular semiprimos e setores de sinal predominante positivo. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto oneroso solicitado ou despesa externa.
