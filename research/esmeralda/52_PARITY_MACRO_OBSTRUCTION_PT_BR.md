# Etapa 52 — Contramodelo macroscópico de paridade para a soma centrada

11/12/2026. Base 30257b4005221b80be01fdfe20287ea131cf606c. Lidas as etapas 49–51, 48, 38, 22–23 e 25. Mudança deliberada: em vez de ampliar outra vez o crivo, testar se a informação de setores e a assíntota assinada discriminam a paridade. Resultado macroscópico incondicional, contramodelo explícito de informação agregada, NÃO contramodelo da conjectura nem de todas as hipóteses pontuais do projeto.

## 1. Enunciado

Use A(t)=sum_{d|t}lambda(d)(log t-2 log d)_+, H=2n+1. Para 0<c<1/3 fixo, ponha z=N^c, x=2/c, f(v)=1_{v>=1}/v, e medidas localmente finitas

    M_+ = delta_0 + sum_{j>=1} f^{*j}(v)dv/j!,
    M_- = delta_0 + sum_{j>=1} (-1)^j f^{*j}(v)dv/j!.

Como na Etapa 25, M_+ tem densidade de Buchstab omega e a cumulativa de M_- é a função de Dickman rho. Nesta rodada estudamos A, NÃO o coeficiente de Vaughan b_R da Etapa 25. Defina

    G(x)=integral_{[0,x/2]} (x-2v) omega(x-v) dM_-(v).

Então incondicionalmente, com os cortes congelados e SEM kernel dentro das janelas,

    (1/(3N²)) sum_{N²<t<4N², mu²(t)=1, P^-(t)>z} A(t) -> G(x).

A projeção ímpar tem limite exatamente 1. Portanto a reponderação não negativa a(t)=1+lambda(t) nos livres de quadrados, que elimina TODOS os primos, tem soma centrada macroscópica normalizada tendendo a 2(G(x)-1). Esta é uma sequência aritmética verdadeira de pesos, não uma janela vazia de primos.

Para x>=6, existe C absoluta tal que

    |G(x)-2| <= C x / floor(x/2)!.
    |2(G(x)-1)-2| <= 2C x / floor(x/2)!.

Logo o contramodelo preserva aproximadamente o termo principal 2 mesmo quando a massa dos primos ponderados é zero. A tolerância é fatorial em 1/c, menor assintoticamente que a tolerância da Etapa 48 no seu regime c=1/[40(4K+6)]. Não se conclui que a sequência ponderada satisfaz TODAS as estimativas pontuais da Etapa 48: o resultado abaixo é macroscópico e mostra somente insuficiência de uma classe de informações agregadas.

## 2. Demonstração do limite aritmético

Escreva t=d m, d<=sqrt(t), lambda(d)=mu(d) nos livres de quadrados. A condição t em (N²,4N²) implica d<=2N, e para d<=N todos os t da janela admitem o divisor curto d. A faixa d>N tem peso log(t/d²)<=log 4, portanto custo o(N²): o teorema uniforme de de Bruijn sobre rugosos dá #m<=4N²/d com P^-(m)>z <<_c N²/(d log z) para d<=2N. A soma dos recíprocos de d rugosos quadrado-livres até 2N é O_c(1), por Mertens e o produto sum_{j<=2/c+1}(sum_{z<p<=2N}1/p)^j/j!. A mesma estimativa permite substituir log(t/d²) por log(N²/d²), com erro O_c(N²/log z).

A exclusão de repetições no cofator m e entre d,m é o(N²) depois de pesar: para cada d livre de quadrados rugoso até 2N, a contagem de m<=4N²/d divisíveis por p², p>z, é <=(4N²/d) sum_{p>z}p^-2; a contagem com p|gcd(m,d) é <=(4N²/d) sum_{p|d}1/p. Esta última soma é O_c(1/z); use log t=O(log N) e a soma limitada de 1/d. Não há hipótese de distribuição de primos na escala sqrt(t).

Para d<=N e v=log d/log z, o teorema de de Bruijn (1950, fórmula (1.7)) e Mertens implicam, uniformemente em v no compacto [0,x/2],

    # {m: N²/d<m<=4N²/d, P^-(m)>z}
      = (3N²/(d log z)) [omega(x-v)+o_c(1)].

De fato log(N²/d)/log z=x-v>=x/2>1; o integral exponencial de de Bruijn converge para omega uniformemente nesse compacto por continuidade, e os dois extremos têm razão 4. A convenção p<z ou p<=z muda no máximo a contribuição de múltiplos de um primo z, de ordem O(N²/(dz)), absorvível. Multiplique por (x-2v)log z e mu(d). A medida sum_{d<=N, P^-(d)>z} mu(d)/d delta_{log d/log z} converge fracamente a M_- restrita a [0,x/2], por Mertens para recíprocos e expansão finita em tuplas de primos distintos; repetições custam o(1). A fronteira x/2 não tem átomo e o peso ali é zero. Isto dá G(x). Os primos têm A(p)=log p, os compostos quadrado-livres de paridade ímpar têm A(t)=0 (Etapa 35), e o PNT dá a massa ímpar normalizada 1. A projeção 1+lambda(t) duplica somente a parcela par, logo o limite afirmado.

Cortes dependentes de n em [N,2N) podem ser recuperados por convergência fraca e controle de uma faixa estreita junto a c, mas não são necessários para a proposição. Não substituímos o kernel W por 1 como se fossem equivalentes; a proposição é explicitamente sem kernel.

## 3. Estimativa fatorial e sinal do coeficiente

Pela simetria na convolução, v f(v)=1_{v>=1}; assim v a_+(v)=M_+([0,v-1]), v a_-(v)=-M_-([0,v-1]). Seguem as equações de Buchstab e Dickman e

    dM_-(v)=delta_0 - 1_{v>=1} rho(v-1)/v dv,
    ||M_-||_TV=2.

A positividade, monotonicidade e limite zero de rho seguem de v rho(v)=integral_{v-1}^v rho(t)dt, que também dá rho(v)<=1/floor(v)!. A integral total de rho é exp(gamma), como nas Etapas 47–48.

Para explicitar a velocidade da convergência de omega, seja L_k=sup |omega'(u)| nos intervalos abertos (k,k+1), para k>=2 (derivadas laterais nos extremos). A função é contínua e localmente absolutamente contínua em [2,infinito), 0<=omega<=1; a equação u omega'(u)=omega(u-1)-omega(u) implica para k>=3

    L_k <= (1/k) max(L_{k-1},L_k).

Logo L_k<=L_{k-1}/k e L_k<=2 L_2/k!. Somando a variação de omega de u até infinito, e usando o limite exp(-gamma) de de Bruijn, obtemos |omega(u)-exp(-gamma)|<<1/floor(u)! para u>=3. A integração do termo constante, incluindo a massa de M_- em 0, dá exatamente

    integral_[0,x/2] (x-2v) dM_-(v) = 2 integral_0^{x/2} rho(v)dv.

Por integração por partes, o fator no extremo x/2 é zero, e no extremo 0 usa-se a cumulativa prévia igual a zero. O erro de substituir omega(x-v) por exp(-gamma) é <=2x sup_{s>=x/2}|omega(s)-exp(-gamma)|. A cauda da integral total de rho é O(1/floor(x/2)!). Isto prova as duas estimativas fatoriais. Não se atribui sinal à diferença G-2: a correção negativa de Dickman sozinha não controla o erro oscilatório de Buchstab.

## 4. Obstrução adicional para dados de cofatores: modelo contínuo

No simplex de expoentes >=1 com soma x, dê a cada setor de j fatores a densidade de convolução f^{*j}(x)/j!. A projeção par multiplica essa densidade por 2 se j é par, e por 0 se j é ímpar. É uma medida não negativa sem setor de um primo. Fixados k fatores marcados de soma v<x, o restante tem densidade omega(x-v) no modelo original, e

    omega(x-v) + (-1)^k a_-(x-v)

na projeção par (fora do átomo de cofator vazio). Isto decorre diretamente da expansão em número de fatores restantes; os fatores marcados carregam a paridade (-1)^k. A densidade da diferença tem módulo rho(x-v-1)/(x-v) <=1/floor(x-v)! para x-v>=1. Em particular, se v<=x/2, a diferença absoluta é <=1/floor(x/2)!. O mesmo vale para a diferença relativa, com uma constante absoluta, para x suficientemente grande pois omega(s)->exp(-gamma)>0. Não é uma afirmação sobre progressões ou divisores fixados numa janela real: é a identidade exata de marginais de cofatores no modelo de expoentes. Assim, informação de contagem marginal neste modelo até meia escala e o momento centrado de precisão da Etapa 48 não distinguem a projeção par. Com c da Etapa 48, x/2=40(4K+6), e x/floor(x/2)! = exp(-(160+o(1))K log K), frente a e_K=exp(-(2+o(1))K log K). Comparação de escalas, não de erros observados. Majorantes positivas de setores e bordas no modelo são preservadas até fator 2, mas não se alega que constantes explícitas de todas as majorantes pontuais anteriores permaneçam válidas.

Decisão: buscar um dado sensível à paridade que não se reduza a uma marginal agregada de cofatores. Por exemplo, uma correlação bilinear de Möbius em pares de fatores na região crítica, ou uma cota assinada que acople setores distintos. A presente obstrução NÃO prova impossibilidade geral do método de Poisson, nem que RH seja insuficiente para Legendre. Ela impede inferir o ganho decisivo apenas da aproximação agregada e das marginais acima. Nenhuma cota pontual E/H<2 obtida.

## 5. Fontes e testes

Fontes primárias: N. G. de Bruijn, On the number of uncancelled elements in the sieve of Eratosthenes (1950), p.248, fórmulas (1.3)–(1.7), https://people.clas.ufl.edu/alladik/files/de-bruijn-on-the-number-of-uncancelled-elements-in-the-sieve-of-eratosthenes-1950.pdf ; A. Granville, Sieving intervals and Siegel zeros, DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf . Ambas as páginas foram conferidas visualmente. O exemplo clássico de paridade é de Selberg/Iwaniec; não se reivindica novidade para ele. A aplicação específica ao coeficiente A e a derivação de G acima são a contribuição desta rodada. Para integral de Dickman, usamos a identidade clássica registrada nas Etapas 47–48; referência adicional Lagarias, Euler's constant: Euler's work and modern developments, seção 3.5–3.6. A integração e os limites acima são nossas deduções, não citações literais.

Código parity_macro_obstruction_test.js: corpo de run efetivamente executado em V8 antes de publicar. Modelo discreto de exp(±sum_{j>=m} q^j/j), com coeficientes multiplicados por n!, inteiros que contam permutações com ciclos permitidos. Enumeramos independentemente partições em comprimentos de ciclos, pesos n!/(prod j^{mult} mult!), e todos os subconjuntos de fatores rotulados para calcular o coeficiente centrado. Comparamos a soma com a convolução de coeficientes, a projeção ímpar e os marginais marcados. Relatório: {"cases":105,"partitions":2657,"marked":2930,"recurrences":120}. BigInt exato nas contagens; pesos de comprimentos inteiros, não logaritmos de primos. O teste discreto não certifica o limite contínuo, a velocidade fatorial, nem janelas aritméticas reais. Não se alega execução separada de Node ou certificação Lean.

Sem merge, PR, build remoto solicitado ou despesa externa. Commit [skip ci]. Revisão independente e originalidade pendentes. Legendre e RH permanecem em aberto.
