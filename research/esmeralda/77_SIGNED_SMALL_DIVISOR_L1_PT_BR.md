# Etapa 77 — Cancelamento assinado em norma L1 das marginais de divisores pequenos

12/12/2026. Base 2537b48967ee1d0bcdfb250795f90ddc23ea0486. Lidas 75–76, 30, 35, 38, 46, 48–52, 55–56, 58, 62, 64–66. Mudança deliberada: abandonar a soma de majorantes positivas dos semiprimos e obter cancelamento de sinais simultaneamente em muitos divisores reais. A demonstração a seguir reutiliza o lema de fases da etapa 65, não a sua assíntota final como caixa-preta. Incondicional em relação a RH, sujeita à revisão independente desse lema e da presente dedução. Sem reivindicação de originalidade.

## 1. Enunciado

X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. A_j(t) são as duas somas centradas da etapa 65 (j=1 logaritmo, j=0 sem logaritmo). Fixe epsilon=1/100000, eta=epsilon/4, delta=epsilon/100=1/10000000. Para D inteiro e Q>=1, defina

    B_j(D,Q)=sum_{D|t,(t,Q)=1} mu²(t) W(t) A_j(t).

Então, uniformemente em 1<=Q<=n^delta e para j=0,1,

    sum_{2<=D<=n^delta} |B_j(D,Q)| << H exp(-c sqrt(log n)).

Mais precisamente,

    |B_j(D,Q)| << tau(D) [ (H/D) exp(-c sqrt(log n)) + n^(1-eta) ].

Se D não é livre de quadrados ou (D,Q)>1, B_j=0. Para D>1, o momento j=1 é EXATAMENTE uma parcela assinada do setor par físico livre de quadrados E_Q^sf: os primos da janela não são múltiplos de D e os compostos livres de quadrados ímpares têm A_1=0 (etapa 35). A norma L1 é sobre as SOMAS ASSINADAS por D, não sobre os coeficientes individuais. O ganho perante a etapa 65 é o fator 1/D no erro do modo zero; uma aplicação ingênua de inclusão-exclusão à assíntota uniforme daquela etapa acumularia n^delta erros exponenciais e não provaria esta conclusão.

## 2. Expansão exata com divisor imposto

Trate D livre de quadrados, (D,Q)=1. Para t dividido em divisor curto l<=n e cofator, reparta D entre ambos: D=D1 D2, D1|D, l=D1 u, t/l=D2 v. Em suporte livre de quadrados a repartição é única. A contribuição é mu(D1) mu(u) mu²(v), com (uv,DQ)=1, (u,v)=1, u<=n/D1. Expandir a última coprimalidade por sum_{k|u,v} mu(k); escreva u=k r,v=k s. Depois de usar mu(kr)=mu(k)mu(r)1_{(k,r)=1} para k livre de quadrados, e a identidade análoga para mu², o fator mu(k) desaparece por mu(k)^2=1. Restam k livre de quadrados, (k,DQ)=1, M=kDQ, f_M(r)=mu(r)1_{(r,M)=1}, mu²(s)1_{(s,M)=1}. Expanda mu²(s)=sum_{a²|s}mu(a) e a coprimalidade de s/a² por e|rad(M), com (a,M)=1, mu(e). Assim a expansão para cada D1 é

    mu(D1) sum_{k,a,e} mu(a)mu(e) sum_{r<=n/(D1 k)} f_M(r)
                       sum_{i>=1} W(D k² a² e r i) L_j(D k² a² e r i,D1 k r),

onde k,a,e têm as restrições acima, L_0(t,l)=1, L_1(t,l)=log(t/l²). A igualdade inclui inteiros não livres de quadrados: os termos de inclusão-exclusão os anulam, não se impõe liberdade de quadrados depois da expansão. O corte é exatamente r<=floor(n/(D1 k)). A dependência de D1 no log e no corte NÃO deve ser descartada.

## 3. Erros com economia de potência por repartição

Trunque k,a<=T=floor(n^(epsilon/2)) antes de expandir e. Os termos removidos só ocorrem em t divisível por algum s², s>T. Pelo argumento de contagem das etapas 35,64, há O(H/T+n^(2/3)) tais inteiros: até s=n^(2/3) conte múltiplos; acima fixe o cofator t/s²=O(n^(2/3)), e o intervalo admissível de s tem comprimento <=1. Por inteiro e por repartição, a soma absoluta antes de e é O(tau(t)^3 log n). Use tau(t)^3 log n << n^(epsilon/8), possível pela cota elementar de divisores. A cauda é O(n^(1-eta)), inclusive o termo n^(2/3).

Ponha Y=H/(D k²), Z=X/(D k²), b=a²e, U=n/(D1 k). Temos M<=n^epsilon, b<=n^(2epsilon), D k² b<=n^(4epsilon), U>=n^(1-epsilon); no máximo n^(2epsilon) escolhas k,a,e. A função de Poisson é g_r(v)=w(v) log((X+Hv)/(D1 k r)^2) ou w(v). A amplitude é (Y/(br)) ghat_r(hY/(br)), fase -h Z/(br). As duas integrações por partes da etapa 65 dão custo absoluto dos modos não nulos O((br/Y)(1+log(U/r))) por r, com fator adicional O(1/K) para |h|>K. De fato o log físico é 2log(U/r)+O(1/n), e suas duas derivadas em v são limitadas; w,w' anulam-se nos extremos. Para r<=n^(1-10epsilon), a soma por k,a,e é O(n^(1-16epsilon)log n); depois das escolhas, O(n^(1-14epsilon)log n). Para |h|>n^(12epsilon), usar sum r<=U O(r) << U² e D k² b<=n^(4epsilon) daria, mesmo sem aproveitar k²/U², O(n^(1-6epsilon)log n) no total; com b<=n^(2epsilon), D<=n^delta e k² U²<=n², obtém-se O(n^(1-7epsilon)log n). Ambas sobram em relação a eta.

Nos modos restantes, beta=-h/(D k² b) está entre n^(-6epsilon) e n^(12epsilon) em módulo; M<=n^(2epsilon) e r>=n^(1-10epsilon), exatamente a faixa do lema da etapa 65. A amplitude tem supremo e variação por bloco diádico O(n^(32epsilon)log n), pois Y/(br)<<n^(10epsilon), |hY/(br)|<<n^(22epsilon), e derivar em r custa 1/r além dos fatores já contabilizados. O lema e somação parcial dão n^(199/200); após amplitudes, escolhas e frequências o erro é O(n^(199/200+46epsilon)log² n)=O(n^(1-eta)). Não se requer estimativa de primos na janela. O lema base usa Vaughan coprima e van der Corput; seus parâmetros foram revistos, sem alegar uma segunda prova independente.

## 4. Modo zero: cancelamento antes da soma em D

Para cada k<=T, restaure a>T APENAS no modo zero. O custo por repartição é O((H/D) log³ n/T), pela soma harmônica em r, sum_{e|rad M}1/e<=1+log M, sum_{a>T}a^-2<<1/T, sum k^-2 convergente. O fator 1/D é mantido. A densidade do cofator depois dessa restauração é d(M)=zeta(2)^(-1)prod_{p|M}p/(p+1). O modo zero restante é

    (H/D) sum_{k<=T, mu²(k)=1,(k,DQ)=1} k^-2 d(M)
        sum_{r<=U} f_M(r)/r * [J(D1,k)-2log r]

para j=1, J(D1,k)=integral w(v) log((X+Hv)/(D1 k)^2)dv; para j=0 substitua o colchete por 1. O fator mu(D1) deve multiplicar a expressão inteira.

A série de f_M é zeta(s)^(-1)prod_{p|M}(1-p^-s)^(-1). Em s=1, valor 0 e derivada M/phi(M). A estimativa clássica M_mu(y)<<y exp(-c0 sqrt(log y)) foi conferida em Green–Tao, Quadratic uniformity of the Möbius function, Exemplo 1, p.1864, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; a identidade de Vaughan está no Lema 4.1, p.1876; ambas páginas conferidas visualmente. A estimativa coprima da etapa 65 segue de f_M=mu*1_{M-smooth}: separar r<=sqrt(y) e r>sqrt(y), usando sum_{r M-smooth}1/r<<1+log log(3M) e sum_{r M-smooth}1/sqrt(r)<=exp(C sqrt(log(3M))). Como y>=U>=n^(1-epsilon) e M<=n^epsilon, a primeira parte herda o exponencial clássico, a segunda custa y^(3/4) exp(C sqrt(log(3M))). Por soma parcial as caudas das séries ponderadas por 1/r e log r/r são O(exp(-c sqrt(log n))) uniformemente. Os valores em 1 são 0 e -M/phi(M), respectivamente. J=O(log n), absorvível pela redução de c.

Portanto, antes de multiplicar por mu(D1), o termo principal da repartição no momento j=1 é

    2(H/D) sum_{k<=T, mu²(k)=1,(k,DQ)=1} k^-2 d(M) M/phi(M),

e em j=0 é zero. O termo principal NÃO depende de D1; não é necessário restaurar k>T. O erro do modo zero é O((H/D) exp(-c sqrt(log n))), incluindo restauração de a. Somar sobre D1|D, com os sinais mu(D1), anula o termo principal exatamente pois D>1. Isso prova a cota por D da seção 1. Finalmente sum_{D<=Z}tau(D)/D << (1+log Z)^2 e sum_{D<=Z}tau(D)<=Z² (a cota trivial basta). Assim o custo das economias de potência somadas é O(n^(1-eta+2delta)), menor que H exp(-c' sqrt(log n)); absorva os logs da primeira soma no exponencial. A norma L1 enunciada segue, sem RH.

## 5. Consequências e limites

Para qualquer família de coeficientes complexos alpha_D de módulo <=1, dependente de n, a soma física de W mu² A_j, filtrada por Q e multiplicada por sum_{2<=D<=n^delta,D|t} alpha_D, é o(H/log^A n) para todo A fixo. Em j=1 isso significa cancelamento real entre setores pares. Por exemplo, o peso conta todos os primos <=n^delta que dividem t (com multiplicidade de INCIDÊNCIAS, não multiplicidade de potência); o cancelamento vale mesmo se o subconjunto de primos for escolhido depois de ver a janela. A mesma afirmação vale para os divisores compostos pequenos, inclusive a escolha de sinais para maximizar a soma. Pesos de crivo com suporte nessa faixa e termo constante 1 não alteram a soma assinada mais que o(H/log^A n). Não se conclui que o indicador integral de ausência de fatores <=n^delta possa ser substituído por esses pesos com erro pequeno: os divisores além do suporte e o erro ABSOLUTO do crivo permanecem. Não se deduz cancelamento separado do setor de semiprimos ou de seis fatores, nem cota global E_Q/H<2. Não há nova cota para R_Q; a remoção de quadrados é física por mu², não uma avaliação adicional de R_Q. A faixa de delta é deliberadamente conservadora.

## 6. Testes executados

signed_small_divisor_l1_test.js: corpo de run executado em V8 antes da publicação. 213064 comparações exatas de repartições, 78340 comparações da expansão total (incluindo não livres de quadrados e não coprimos), 1452 projeções ímpares compostas, 2276 comparações agregadas de janelas em BigInt e 10 verificações dos orçamentos de expoentes. Crivo SPF até 8192; divisores impostos D<=48, Q=1,2,6,15. Logaritmos substituídos por pesos inteiros completamente aditivos p%13+1; o corte de divisor permanece o corte aritmético exato. Não se testou a assíntota em n que satisfaça n^delta>=2: a escala é gigantesca, e as experiências finitas são de identidades, não de limites. Os testes não certificam o lema analítico, as constantes, RH, Lean, novidade científica ou um limiar efetivo. Sem revisão independente. Legendre e RH continuam em aberto.
