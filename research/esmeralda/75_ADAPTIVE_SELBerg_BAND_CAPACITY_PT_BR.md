# Etapa 75 — Crivo de nível adaptativo por bandas e cota parcial da parcela par

12/12/2026. Base e8f27eb43c192a0930c493886cda25d9e48fcc2d (74). Lidas novamente 67,68,72–74,30,38,51. Mudamos o nível dos pesos de Selberg por bandas do primo externo, aproveitando o orçamento de Robert–Sargos que varia com o tamanho do fator. O ganho é uma cota pontual mais forte para o núcleo de triplos e uma cota direta para uma faixa explícita do setor par de semiprimos. Incondicional em RH; não é prova de Legendre/RH nem reivindicação de originalidade.

## 1. Enunciados

X=n², H=2n+1, B=X+H, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Seja T_delta a massa de triplos distintos p<q<r em (X,B) com pq>n^(4/3-delta), como na etapa 73.

Para delta=69/1000, obtemos

    limsup T_delta(n) log n/H < 2491/10000 < 1/4.

O nível de observação residual da classe 67 diminui de 61/48 para 3793/3000=1.264333..., SEM afirmar distribuição de incidências até esse nível.

Além disso, seja E^(2)_[a,b],Q a contribuição física de A(t) no setor livre de quadrados t=pq, p<q, n^a<=p<=n^b, (t,Q)=1, na janela. Para 1/2<=a<b<=3/4,

    limsup E^(2)_[a,b],Q/H <= 6 log((3-2a)/(3-2b)).

A cota é uniforme em Q arbitrário (retiramos o filtro numa majorante positiva). Em particular a banda completa [1/2,3/4] satisfaz limsup E/H <=6 log(4/3) < 7/4. Uma escolha FIXA de 64 bandas dá cota racional <1737/1000. A parte restante dos semiprimos, e os setores de quatro ou mais fatores, não estão incluídos. Não se soma este majorante a uma contribuição de triplos ímpares como se fossem a mesma parcela.

## 2. Lema adaptativo

Fixe 1/2<=a<b<=3/4 e 0<epsilon<=1/1000, L=floor(n^ell), ell=1/2-b/3-epsilon. Seja 0<=y(p)<=C fixo em módulo, podendo depender de n, para primos na banda [n^a,n^b] (com qualquer convenção nos extremos). Para os pesos quadráticos da etapa 73, G(L)=sum_{i<=L}mu²(i)/phi(i)=log L+O(1), lambda_1=1, |lambda_i|<=1, alpha(d)=sum_{[i,j]=d}lambda_i lambda_j, temos

    sum_p y(p) sum_m W(pm) (sum_{i|m,i<=L}lambda_i)^2
       = H/G(L) sum_p y(p)/p + O_{epsilon,C}(n^(1-epsilon/4)).

A soma sobre m é majorante da massa dos cofatores com P^-(m)>L, pois nesses o quadrado vale 1 e nos demais é >=0. Para pesos externos limitados mas assinados, a identidade assintótica continua válida, embora a desigualdade de crivo não seja utilizada para eles. O nível depende do extremo SUPERIOR da banda, não de um primo individual dentro dela. Usamos um número FINITO de bandas, logo os pesos alpha são independentes do primo externo em cada aplicação de Robert–Sargos. Não se aplica o teorema a um peso cruzado arbitrário alpha_p(d).

A identidade diagonal sum alpha(d)/d=1/G(L) e o limite dos pesos seguem da inversão descrita nas etapas 73–74: escreva z_s=mu(s)/(phi(s)G), lambda_i/i=sum_{k<=L/i}mu(k) z_{ik}; então sum_{s|i} lambda_i/i, com i variável múltiplo de s, é z_s; use gcd(i,j)=sum_{s|i,j}phi(s). A cota |lambda_i|<=1 resulta de incluir os produtos de divisores de i e inteiros coprimos a i até L/i em G. G(L)=log L+O(1) pela convolução de 1/m com os coeficientes do produto 1+(p^-s-p^-2s)/(p(p-1)), absolutamente somáveis com peso 1+log m e soma 1. Esta parte não depende de estimativas de primos locais.

### Orçamento do erro (revisão da etapa 74 em faixa maior)

Poisson em j para W(p d j) dá H/(pd) sum_h what(hH/(pd)) e(-h n²/(pd)); o modo zero é exatamente H/G sum y(p)/p. Parta os fatores em caixas diádicas p~P, d~R, D=PR; u=log P/log n<=b+O(1/log n), v=log R/log n<=2ell+O(1/log n). Os coeficientes alpha(d) são O_s(n^s) para todo s>0 por |alpha(d)|<=tau(d)^2. Para D<=n^.99 o custo absoluto dos modos não nulos é O(n^(.98+s)) (duas integrações por partes, erro O(pd/H) por produto, multiplicidade <=tau(pd), absorva pesos e multiplicidade numa única perda n^s). Somar caixas custa logs. Isso cobre d=1.

Para D>n^.99, P>>n^.5, R>>n^.24, D<<n^1.25. Usamos Robert e Sargos, Three-dimensional exponential sums with monomials, J. reine angew. Math. 591 (2006), 1–20, eqs. (1.1),(1.3), páginas 1 e 2 conferidas visualmente nesta rodada: https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf . Fase h n²/(pd), K~|h|, parâmetro K n²/D>1, expoentes (1,-1,-1), coeficientes A(h,p)B(d). O termo h=1 isolado pode ser representado por h'=2, K=1, parâmetro n²/(2D), com coeficiente zero nos demais índices; negativos por conjugação. A amplitude não é separável a priori. Como na etapa 74, com U=D/H, z=log(pd/D) em [0,log 4], use chi suave suportada em (-1,2) e igual a 1 nessa faixa; expanda periodicamente em z a função chi(z)U^-1 exp(-z) what((h/U)exp(-z)). As derivadas 0,1,2 de what são O((1+|s|)^-3) por três integrações por partes (incluindo fronteira de segunda derivada). Para V=1+K/U, os coeficientes têm envelope B_j independente de h: B_0<<U^-1 V^-2, B_j<<U^-1 min(V^-2/|j|,V^-1/j²). Sua soma é O(U^-1 V^-2 log(2V)); cada modo é separável em p,d e o coeficiente de Fourier normalizado depende somente de h. Não há corte cruzado de produto nesta aplicação.

O teorema fornece, antes do envelope, a cota

    (KD)^(1+sigma) [(n²/(D²R))^(1/4)+(KP)^(-1/4)
                     +R^(-1/2)+(K n²/D)^(-1/2)].

Para U>=1, a soma em K dyádico das parcelas com (K/U)^(1+sigma+j)(1+K/U)^-2 log(2+2K/U), j=0,-1/4,-1/2, converge uniformemente para sigma pequeno. Resultam os quatro termos

    (UD)^sigma [n^(1/2) D^(1/2) R^-1/4
      +n^(1/4)D^(3/4)P^-1/4+D R^-1/2+D n^-1/2].

Substitua D=PR antes de maximizar. Os expoentes são limitados respectivamente por

    3/4+b/3-epsilon/2 <= 1-epsilon/2,
    1-3epsilon/2,
    1/2+2b/3-epsilon <= 1-epsilon,
    1/2+b/3-2epsilon <=3/4-2epsilon.

As desigualdades são válidas até b=3/4, graças à folga epsilon. Para U<1 e D>n^.99, a amplitude multiplicada por KD é <<H U²/K<=H/K. Os quatro fatores entre colchetes do teorema, para K>=1, são O(n^(-.055)), O(n^(-.125)), O(n^(-.12)), O(n^(-.5)), respectivamente, a menos de constantes; o primeiro vem de (2-2*.99-.24)/4=-.055. A série em K converge mesmo com a perda K^sigma e o log(2K/U), que é O(log n+log K) pois U>>n^(-.01). Assim não usamos frequência K<1 fictícia.

Escolha sigma=epsilon/100, perda de pesos e multiplicidade n^(epsilon/50) e absorção dos logs e caixas por n^(epsilon/20). Como UD<<n^1.5, a perda no caso U>=1 é <=n^((.015+.02+.05)epsilon), menor que n^(epsilon/4); no caso U<1 há margem maior. Logo os erros somados são O(n^(1-epsilon/4)). As constantes podem depender de epsilon e da norma dos pesos; não há uniformidade reivindicada quando epsilon->0 simultaneamente com n. O argumento usa somente o teorema publicado e a diagonal elementar do crivo; não requer as assíntotas centradas das etapas 63–65 nem RH.

## 3. Núcleo de triplos: constante racional

delta=69/1000, c=2/3-delta=1793/3000, b=2/3+delta=2207/3000, d0=4/3-delta=3793/3000. Cada fator p de T satisfaz p>n^(2d0)/B e p<B/n^d0. Logo todos excedem n^(2/3-2delta)/(1+1/n)^2. Ponha y(p)=(log p/log n-c)_+/(3delta). A soma dos três pesos excede 1 porque log(pqr)/log n>2. Assim T<= soma sobre primos externos com y>0 dos cofatores rugosos com W(pm)y(p). Como b<3/4, c>1/2 e o nível máximo ell<=1/3, todos os cofatores dos triplos admissíveis têm fatores >L para n grande. Para o pequeno corte superior entre n^b e B/n^d0, podemos ampliar b por qualquer h>0 fixo ainda abaixo de 3/4 e aplicar o lema à banda extra; o termo principal normalizado tende a zero quando h->0 DEPOIS do limsup, e os erros são o(H/log n). Não se descarta uma faixa móvel supondo um TNP local.

Divida [c,b] em 64 bandas iguais [a_j,z_j], disjuntas salvo extremos (use intervalos semiabertos). Fixe epsilon=1/1000. O lema por banda e o TNP por somação parcial (medida de recíprocos dos primos du/u em compactos positivos) dão

    limsup T log n/H <= sum_j integral_{a_j}^{z_j}
                    (u-c)/(3delta u ell_j) du,
    ell_j=1/2-z_j/3-1/1000.

Como u>=a_j e y>=0, cada parcela é <=[(z_j-c)^2-(a_j-c)^2]/(6delta a_j ell_j). A soma racional J_64 foi certificada exatamente por BigInt:

    J_64 <= 249060789/10^9 < 2491/10000 < 1/4.

Apenas a primeira desigualdade usa arredondamento para cima, calculado por divisão inteira; as outras foram verificadas racionalmente. Não se utiliza um integral aproximado para certificar a margem.

Para a classe restrita da etapa 67, caso os triplos fora do núcleo sejam excluídos por preservação de incidências, C'<=2T, S'<=log B C'. Portanto limsup C' log n/H < .4982, limsup S'/H<.9964. Trata-se de CAPACIDADE de remoção, não de minorante da massa real de primos da janela. A informação para excluir todos os outros triplos ainda não foi demonstrada. A lacuna de expoentes entre o supremo 5/4 da etapa 72 e este alvo é 43/3000, mas a fronteira 5/4 é geométrica e NÃO uniforme em todos os pares.

## 4. Aplicação à parcela par física

Para semiprimo distinto t=pq na janela, p<=n<q e A(t)=2 log p, pela soma sobre d=1,p. Para p em [n^a,n^b], 1/2<=a<b<=3/4, o cofator primo q>n, logo está sempre acima de qualquer nível ell<=1/3. Retirar (t,Q)=1 só aumenta a contribuição positiva. Aplique o lema por bandas com y(p)=2 log p/log n, de módulo <=2. Multiplicando por log n, o erro continua o(H), e o TNP por somação parcial fornece

    limsup E^(2)_[a,b],Q/H <= sum_j 2(z_j-a_j)/ell_j.

Com epsilon fixo, refine uma partição FINITA e só depois deixe epsilon->0, tomando o limsup em n antes de cada limite de parâmetros. A integral resultante é

    2 integral_a^b du/(1/2-u/3) = 6 log((3-2a)/(3-2b)).

Para [1/2,3/4], a escolha fixa de 64 bandas e epsilon=1/1000 dá soma racional V_64<=1736053246/10^9<1737/1000<7/4. A integral ideal é menor, mas o certificado fixo já prova a cota estrita. É uma cota de um subconjunto REAL de E_Q^sf, sem pesos artificiais. Não limita o restante dos semiprimos; em particular não se extrapola o lema até b=1, onde os expoentes acima falham. O setor de quatro fatores é não positivo pela etapa 38; os positivos de seis ou mais fatores e os semiprimos fora da banda continuam sem orçamento global suficiente. Não há melhoria de quadrados próprios nem da cota total decisiva E_Q^sf/H<2.

## 5. Testes realmente executados

adaptive_selberg_band_test.js, corpo run executado em V8 antes da publicação da representação textual. 24 diagonais exatas e 300 limites de pesos em frações BigInt; 328 comparações de expansões locais ponderadas exatas em BigInt; 6309 testes de rugosidade/unidade dos pesos; 137 coberturas exatas de triplos por potências inteiras; 822 verificações geométricas em BigInt; 3831 semiprimos na banda identificados; 514 verificações racionais dos expoentes e constantes. Fatoração segmentada nas bases abaixo; seleção de bandas e pisos de níveis para as amostras usa ponto flutuante (não é certificação da fórmula assintótica); W tem numerador inteiro e denominador H^4. A tabela usa logs e normalização flutuantes, para diagnóstico. Os testes não certificam Robert–Sargos, a existência de limiar efetivo ou originalidade.

|n|triplos|semiprimos na banda|T log n/H|cobertura|E^(2)/H|expansões exatas|
|---:|---:|---:|---:|---:|---:|---:|
|128|0|11|0.000000000|0.000000000|0.217761066|11|
|256|0|24|0.000000000|0.000000000|0.370681505|20|
|512|1|43|0.010983773|0.011002668|0.343913476|32|
|1024|3|85|0.016837011|0.019572289|0.357246907|51|
|2048|7|142|0.012745524|0.013297038|0.332721750|82|
|4096|8|263|0.008528579|0.008630354|0.324325379|132|
|8192|17|527|0.010850704|0.011537900|0.370660562|0|
|16384|28|952|0.008007974|0.008467646|0.343986134|0|
|32768|73|1784|0.011963864|0.012319508|0.348309777|0|

## 6. Decisão e limites

Usar níveis de crivo por bandas em vez de um nível fixo global, e aplicar a mesma estimativa positiva também ao setor físico par. A melhoria do alvo de triplos não equivale a uma nova fronteira de distribuição nem a uma percentagem de conclusão da prova. Sem revisão independente, formalização Lean, limiar efetivo, avaliação de originalidade ou prova de Legendre/RH. Nenhum merge, PR, build remoto oneroso ou gasto externo solicitado.
