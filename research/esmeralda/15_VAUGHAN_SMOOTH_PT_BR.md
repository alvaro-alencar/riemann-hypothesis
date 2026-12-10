# Etapa 15 — Vaughan suavizada: controle do Tipo I com ganho de potência

10/12/2026. Continuação do commit 7ad94deeb8b7996121062631f7203d52e71543dc (Etapa 14). Demonstração em texto, condicional a RH quando indicado. Nenhuma reivindicação de originalidade, formalização Lean ou prova de Legendre. O controle de Tipo I é uma aplicação das ferramentas clássicas de Vaughan, soma de Poisson e estimativa de Mertens sob RH.

## 1. Definições

Escreva X=n², H=2n+1, b=X+H=(n+1)². Fixado um inteiro k>=2, seja

    w(v)=(2k+1)!/(k!)² [v(1-v)]^k, 0<v<1, zero fora;
    W(x)=w((x-X)/H);
    J=integral_R W(x) log x dx.

Temos W>=0, integral W=H, J=O_k(H log n), e W se anula nos extremos. A função w e suas derivadas até ordem k-1 se anulam nas fronteiras; sua transformada de Fourier decai como O_k(|u|^-k) por integração por partes. W não é C-infinito; a regularidade indicada basta.

Convolução de Dirichlet é denotada por *. A identidade de Vaughan segue de mu*1=delta_1, Lambda*1=log:

    Lambda=Lambda_{<=V}+mu_{<=U}*log
           -mu_{<=U}*Lambda_{<=V}*1
           +mu_{>U}*Lambda_{>V}*1.

Ver Encyclopedia of Mathematics, https://encyclopediaofmath.org/wiki/Vaughan_identity , e R. C. Vaughan, capítulo The Vaughan Identity, https://doi.org/10.1515/9781400845934.25 . As duas parcelas centrais são aqui agrupadas em I; a última é B. Defina alpha_V(m)=sum_{e|m,e>V} Lambda(e)=log m-sum_{e|m,e<=V} Lambda(e), que satisfaz 0<=alpha_V(m)<=log m e é zero para m<=V.

Para X>V, a parcela Lambda_{<=V} não contribui. Logo, exatamente,

    S(n)=sum_l Lambda(l)W(l)=I+B,
    B=sum_{r>U,m>V} mu(r) alpha_V(m) W(rm).

## 2. Tipo I via Poisson

Para d<=b, com soma sobre inteiros m positivos (o suporte é positivo),

    sum_m W(dm) = H/d + O_k((d/H)^(k-1)),
    sum_m W(dm) log m = (J-H log d)/d
                        + O_k(log(2n)(d/H)^(k-1)).

De fato, aplique Poisson a g((dm-X)/H), com g=w ou
g(v)=w(v) log((X+Hv)/d) no suporte. A transformada nos modos ell!=0 é (H/d) exp(-2pi i ell X/d) ghat(ell H/d), onde ghat(u)=integral g(v)exp(-2pi iuv)dv. O limite de ghat é O_k(log(2n)|u|^-k) no caso logarítmico: a derivada de ordem k é integrável e as derivadas da parte logarítmica são uniformemente limitadas por O_k(log n) em 0<=v<=1. A soma de |ell|^-k converge. A mesma prova sem log dá a primeira fórmula.

Ponha c(d)=sum_{r e=d,r<=U,e<=V} mu(r)Lambda(e). O suporte é d<=UV, e |c(d)|<=sum_{e|d}Lambda(e)=log d. Aplicando as duas fórmulas, com D=UV<=b,

    I = sum_{r<=U} mu(r)/r [J-H log r-H L_V]
          + O_k(H log n (D/H)^k),
    L_V=sum_{e<=V} Lambda(e)/e.

Na cota do erro usamos sum_{d<=D} d^(k-1)<=D^k. Também L_V=O(log²(2V)) pela estimativa elementar Lambda(e)<=log e.

## 3. Hipótese de Riemann: frequência zero e ganho

Sob RH, a estimativa clássica de Littlewood é M(y)=sum_{r<=y}mu(r)=O_eta(y^(1/2+eta)) para todo eta>0. Referência: Titchmarsh, The Theory of the Riemann Zeta-function, 2ª ed., Teorema 14.25(C); a edição clássica de Titchmarsh também apresenta a equivalência no capítulo sobre as consequências de RH, §5.21–5.22, https://brittlebooks.library.illinois.edu/brittlebooks_closed/Books2011-10/titced0001zetof/titced0001zetof.pdf . Não usamos a conjectura de Mertens com constante 1.

Por soma parcial, a série de 1/zeta(s) e sua derivada convergem localmente em Re(s)>1/2+eta. No ponto s=1, a função tem zero simples e derivada 1. Portanto

    sum_{r>=1} mu(r)/r=0,  sum_{r>=1} mu(r) log r/r=-1,

com caudas O_eta(U^(-1/2+eta) log(2U)) (a primeira dispensa log). Daí

    I=H+O_{k,eta}(H U^(-1/2+eta) log²(2n)
                   +H log n (UV/H)^k).

Escolha 0<epsilon<=1/4, delta=epsilon/8, eta=epsilon/8, U=floor(n^(1-2delta)), V=floor(n^delta), k>=ceil(4/delta). Assim UV<=n^(1-delta), e o erro é O_epsilon(n^(1/2+epsilon)), uniformemente em n grande. O kernel é fixo quando epsilon é fixo; as constantes podem ser grandes. Para epsilon maior, aplicar o resultado com epsilon menor.

**Proposição:** sob RH, para cada epsilon>0 existem esses cortes e um kernel fixo de integral 1 de modo que I=2n+1+O_epsilon(n^(1/2+epsilon)). Não se obtém uma cota para B inteiro. A prova de Legendre requer controlar B de baixo, ou a sua magnitude. Uma lacuna de primos implicaria B=-H+o(n), pois as potências próprias contribuem O_k(log n loglog n) (Etapas 03 e 14).

## 4. Iteração seguinte dentro da mesma rodada

A Etapa 16 estende a prova uniformemente a uma restrição de coprimalidade Q e descarta a faixa U<r<=R=floor(n^(1-3delta/2)) do Tipo II, com o mesmo orçamento. A multiplicatividade de mu permite essa extensão; não estamos inferindo uma nova estimativa de um modelo estatístico.

Sobre os obstáculos conhecidos, Matomäki e Teräväinen, On the Möbius function in all short intervals, https://arxiv.org/abs/1911.09076 (JEMS 2023), obtêm cancelamento uniforme de mu em intervalos de comprimento y^theta, theta>0.55, incondicionalmente. Para r~n²/m e largura H/m, o expoente correspondente, se m~n^a com 0<a<1, é (1-a)/(2-a)<1/2. Portanto esse teorema não pode ser aplicado diretamente às somas internas da faixa crítica. Isso não é uma impossibilidade de usar outros resultados ou a estrutura multiplicativa conjunta. Heath-Brown, Prime Numbers in Short Intervals and a Generalized Vaughan Identity, https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/prime-numbers-in-short-intervals-and-a-generalized-vaughan-identity/D6C21FF61C1489E5856AA5ED276CB0A9 , constitui outro ponto de partida clássico.

Os testes reais e o hash do arquivo conjunto estão registrados na Etapa 16. Main não alterada. Sem execução remota, PR upstream, merge ou gasto externo iniciado.
