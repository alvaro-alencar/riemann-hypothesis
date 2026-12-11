# Etapa 51 — Controle absoluto da fronteira de fatores pequenos, por setor fixo

11/12/2026. Base fb8fa62a4109fe74833a6506001c8cb382ab79ed, Etapa 50. Lidas também Etapas 49, 48, 38, 30, 23, 22 e 20. Resultado incondicional quanto a RH, em texto, sujeito a revisão independente. Não é prova de Legendre nem reivindicação de prioridade. A decisão é controlar uma região de fatores intermediários pelo seu complemento, SEM depender do expoente de rugosidade anterior. O corte no menor fator desta vez é absoluto, por setor fixo, e pode variar com n.

## 1. Enunciado

Mantenha X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, A(t)=sum_{d|t} lambda(d)(log t-2 log d)_+. Para r=2m>=4 fixo, defina

    B_r(n,delta)=sum_{X<t<(n+1)², mu²(t)=1, omega(t)=r,
                    P^-(t)<=n^delta} W(t)|A(t)|.

NÃO se impõe P^-(t)>n^c. A soma inclui todos os fatores pequenos, inclusive 2. Há C_r dependente apenas de r e do kernel fixo tal que, uniformemente para 0<delta<=1/(2r) e n suficientemente grande,

    B_r(n,delta)/H
      <= C_r delta (1+log(1/delta))^(r-3) + O_r(n^(-1/2) log n).

Em particular, para QUALQUER delta(n)>0 tendendo a zero, B_r(n,delta(n))=o_r(H). Para delta fixa em (0,1/r), há ainda o majorante explícito

    limsup B_r(n,delta)/H
      <= 2 r binom(r-2,r/2-1) sum_{s=1}^{r-2} I_s(delta,1/r),

    I_s(delta,b)=integral_0^delta (log(b/u))^(s-1)/(s-1)! du
                = delta sum_{j=0}^{s-1} (log(b/delta))^j/j!.

Nenhuma hipótese de distribuição de primos em intervalos curtos é usada. O primeiro enunciado é uniforme em delta, o segundo toma delta fixa antes do limsup. Nenhuma uniformidade para r crescente.

## 2. Separar TODOS os primos abaixo de um limiar auxiliar

Fixe b em (0,1/r), y=n^b. Para cada t da soma com A(t)!=0, use a identidade da Etapa 38: se o maior primo excede sqrt(t), A(t)=0 para r>=4. De fato, se t=p v, p>=sqrt(t), os divisores curtos estão em v (o caso de igualdade não ocorre para t livre de quadrados), e

    A(t)=log t sum_{d|v}mu(d)-2 sum_{d|v}mu(d)log d=0,

pois v tem r-1>=3 fatores distintos e os dois somatórios anulam-se por expansão binomial (para o log, agrupe por cada primo). Isto revisa o sinal, não apenas a contagem.

Se r-1 primos fossem <=y, seu produto seria <=n^((r-1)b)<n; o último satisfaria p=t/d>sqrt(t), pois d<n<sqrt(t). Logo o coeficiente se anularia. Todos os r pequenos também são impossíveis, pois y^r<n². Assim há no máximo r-2 primos <=y em cada termo não nulo.

Para 0<delta<=b, forme d como o produto de TODOS os primos de t que são <=y. Esta escolha é única; tem s entre 1 e r-2 fatores e d<=y^s, P^-(d)<=n^delta. O cofator v=t/d é livre de primos <=y. Para majorar uma soma absoluta, podemos retirar as exigências de liberdade de quadrados e de número de fatores de v. Pela cota da Etapa 49,

    |A(t)| <= K_r log P^-(d), K_r=2 binom(r-2,r/2-1).

A prova dessa cota foi revisada: a complementação gera metade da soma alternada de valores absolutos; agrupar os dois menores pesos produz o trapézio T(x)=max(0,min(2a,a+b'-|x|)), onde a<=b' são os dois menores logs. As cadeias simétricas nos r-2 índices restantes percorrem o suporte do trapézio em passos >=2b'; no máximo dois termos consecutivos contribuem, com sinais opostos. Cada cadeia custa <=2a e há binom(r-2,r/2-1) cadeias. Nenhuma nova presunção de sinal por número de fatores.

## 3. Crivo de dimensão 1 com constante no termo principal

Para qualquer subintervalo J=(Y1,Y2] da janela, h'=Y2-Y1, a contagem de v tal que dv pertence a J e P^-(v)>y é majorada pelo crivo quadrático de Selberg com pesos suportados em e<=D=floor(y), livres de quadrados. Todos os fatores primos de e são <=y. A densidade de divisibilidade é g(e)=1/e e o erro de cada contagem é <=1, inclusive para intervalos de v com extremos não inteiros. A construção exata da Etapa 30, agora com h(e)=mu²(e)/phi(e), dá |lambda_e|<=1, lambda_1=1, e a forma quadrática ótima 1/G(D), G(D)=sum_{e<=D}h(e). Portanto

    #{v} <= h'/(d G(D))+O(D²).

Revisão do termo principal: a série de h é o produto de zeta(1+s) com a série de a, onde

    (1+h(p)p^(-s))(1-p^(-1-s))
       = 1 + p^(-s)/(p(p-1)) - p^(-2s)/(p(p-1)).

Logo sum |a(k)|(1+log k)<infinito e sum a(k)=1 (produto absolutamente convergente, cada fator local em s=0 é 1). Da convolução h=a*(1/n), segue

    G(D)=sum_{k<=D}a(k) sum_{j<=D/k}1/j = log D+O(1).

A extensão do termo log D é legítima pois a cauda de sum |a(k)| log k tende a zero. A soma harmônica tem erro O(1) uniforme para D/k>=1. Assim a constante diante de log D é exatamente 1, não apenas uma desigualdade de ordem.

A integração por superníveis de W, que são intervalos por unimodalidade, substitui h' por H sem perda de supremo no termo principal. O resto recebe fator ||w||_infty absoluto. Obtemos

    B_r(n,delta)/H <= K_r/G(D)
       * sum_{s=1}^{r-2} sum_{p_1<...<p_s<=y,p_1<=n^delta}
                       log p_1/(p_1...p_s)
       + O_r(n^(r b-1) log n).

No resto usamos no máximo sum_{s<=r-2} y^s inteiros d (mais precisamente todos d<=y^(r-2)), e D², log p_1<=log n. Como rb<1, o erro é o(H) antes de normalizar, uniformemente em delta. Para b=1/(2r), o erro relativo é O_r(n^-1/2 log n). Não se usou uma cota inferior de crivo, nem se presume que v seja primo. Para delta>b, não reivindicamos essa redução com b fixo.

Fonte primária de Selberg: The general sieve-method and its place in prime number theory, ICM 1950, pp.286–292, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 . Texto inicial recuperado nesta rodada; a tentativa de screenshot do PDF retornou erro, portanto não se alega inspeção visual. A forma quadrática e o valor de G são derivados acima e na Etapa 30, não atribuídos à fonte como enunciado específico.

## 4. Medida de Mertens perto de zero: evitar uma troca ilegítima de limites

Defina a soma normalizada

    S_s(n,delta,b)=(1/log n) sum_{p_1<...<p_s<=n^b,p_1<=n^delta}
                                log p_1/(p_1...p_s).

Fixe b>0 e s>=1. Para p_1>n^a, a>0 fixo, a medida discreta de massas 1/p no ponto u=log p/log n converge fracamente a du/u em [a,b], por Mertens. As repetições têm massa o(1), pois sum_{p>n^a}p^-2=o(1). Integração sobre os pontos ordenados fornece a integral de u_1 prod du_i/u_i. Entretanto, isso NÃO justifica diretamente estender a até 0: a medida du/u tem massa infinita ali.

Controle uniforme: Mertens dá sum_{p<=x}log p/p <<log x para x>=2 e

    sum_{p<q<=n^b, q primo}1/q <= C+log(b log n/log p)

para 2<=p<=n^b, C absoluto. A soma de produtos de s-1 recíprocos distintos é <= a potência correspondente dividida por (s-1)!. Agrupe o menor primo em faixas

    2^(-j-1)delta < log p_1/log n <= 2^(-j)delta, j>=0.

Cada faixa recebe massa ponderada (1/log n)sum log p_1/p_1 << 2^(-j)delta, ou é vazia quando o limite superior de p_1 é <2. O restante tem massa <= [C+log(b/delta)+(j+1)log 2]^(s-1)/(s-1)!. Logo, uniformemente para 0<delta<=b e n>=2,

    S_s(n,delta,b) <<_s delta (1+log(b/delta))^(s-1).

A série geométrica em j com peso polinomial converge; por exemplo (x+j)^k<=x^k(1+j)^k para x>=1. Isso é uma estimativa uniforme em delta, mesmo se delta log n for pequeno. Não se utiliza um teorema de Mertens com erro não uniforme após tomar delta variável.

Em particular a contribuição p_1<=n^a pode ser tornada arbitrariamente pequena uniformemente em n tomando a->0. Para delta,b fixos, integre primeiro no compacto [a,b], depois a->0. Assim

    lim S_s(n,delta,b)
       = integral_{0<u_1<...<u_s<b,u_1<=delta} u_1 prod du_i/u_i
       = I_s(delta,b).

A segunda igualdade vem de simetria dos s-1 restantes, dividindo por (s-1)!. Por v=log(b/u), a integral é b/(s-1)! vezes integral_{log(b/delta)}^infinito e^-v v^(s-1) dv. Integrações por partes dão exatamente delta sum_{j=0}^{s-1}(log(b/delta))^j/j!. Para s=1 é delta. A identidade permite quantificar o custo de cada número de fatores pequenos.

Referência primária de Mertens: Ueber einige asymptotische Gesetze der Zahlentheorie, J. reine angew. Math. 77 (1874), 289–338, https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/ (registro original conferido; acesso ao documento integral via EUDML falhou). Enunciados de Mertens e derivação por soma parcial conferidos também em https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf?rev=1548106616 (texto recuperado). Não se alega acesso ao fac-símile original. As deduções da fronteira de menor fator são dadas acima.

## 5. Conclusões e limite científico

Para b=1/(2r), a seção 4, G(D)~b log n e a seção 3 dão o primeiro enunciado, com a maior potência s-1=r-3. A uniformidade garante o corolário delta(n)->0 para r fixo, SEM requerer c>0. Por exemplo, quaisquer fatores <=exp(sqrt(log n)) têm contribuição absoluta o(H) em cada setor fixo r>=4. Para delta fixa em (0,1/r), use qualquer b com delta<b<1/r; a cota limite é K_r/b sum_s I_s(delta,b). Só DEPOIS do limsup deixe b subir até 1/r. A continuidade fornece o segundo enunciado e sua constante explícita. Não se afirma que o majorante seja ótimo.

O caso r=2 não admite a anulação de um primo dominante. Ele já tem A(pq)=2log p para p<q, e Brun–Titchmarsh ponderado da Etapa 22 dá limsup B_2(n,delta)/H <= 4 log(1/(1-delta)) para delta fixa <1. O caso variável delta(n)->0 segue por monotonicidade e limite delta fixa->0. A correção dos quadrados da Etapa 40 não precisa ser repetida, pois o resultado trata exclusivamente livres de quadrados.

Consequência: para qualquer r par fixo, a massa absoluta na borda do menor fator tende a zero uniformemente em janelas entre quadrados, inclusive sem o crivo original. Para r=4 a taxa é O(delta(1+log(1/delta))) e para r=6 é O(delta(1+log(1/delta))³). Assim, fixado um conjunto finito de setores, podemos estudar a região compacta dos expoentes positivos, longe da borda zero, sem presumir o cancelamento entre fatores pequenos. A nova cota é distinta da Etapa 48 (cancelamento ASSINADO conjunto) e Etapa 50 (canto de dois primos grandes). É também distinta da cauda da Etapa 49, onde o número de fatores cresce e a constante depende do corte de rugosidade por L_c.

Limite importante: NÃO se pode tomar r->infinito nessa estimativa com constante C_r, ou escolher o corte de cauda da Etapa 49 após c->0 e alegar que a borda é uniformemente desprezível. O binomial e as constantes de crivo crescem com r. A cota global abaixo de 2H não foi obtida. Próxima direção: estudar o resíduo de poucos fatores dentro da região compacta e preservar sinais, sem repetir apenas otimizações de corte. A desigualdade decisiva continua em aberto. Não há limiar efetivo, originalidade ou formalização Lean estabelecidos.

## 6. Execução efetiva

O corpo de run de small_factor_boundary_test.js foi executado em V8 nesta rodada, com o mesmo corpo textual publicado. Não se alega execução Node separada. Resultado:

    {"vectors":12145,"dominant":33,"excluded":4,"budgets":340,"dpCases":489,"localCases":99}

Os vetores são pesos positivos inteiros em ordem crescente (não se simulam logaritmos exatos de primos); a cota de cadeias, o caso dominante e a contagem máxima de pequenos fatores foram testados por enumeração de subconjuntos. Orçamento de suporte e expoentes testado em inteiros. A decomposição pelo mínimo foi comparada diretamente com uma expansão de simétricas elementares em BigInt para massas inteiras artificiais. O produto local de G foi testado por coeficientes inteiros. Nenhum teste finito certifica a prova assintótica.

Experimento adicional: crivo de primos até y=10^6, com f=delta/b e soma normalizada por log y (portanto S_s/b). Comparação com f sum_{j<=s-1}log(1/f)^j/j!, para s=1..4; cálculos em ponto flutuante, sem inferir limiar efetivo nem testar janelas inteiras. Relatório completo:

|y|f|S_1/b|S_2/b|S_3/b|S_4/b|limites s=1..4|
|---:|---:|---:|---:|---:|---:|---|
|100|0.25|0.15477771|0.17514032|0.09014582|0.02812954|0.25, 0.59657359, 0.8368001, 0.94780831|
|100|0.5|0.28503885|0.26675073|0.12009421|0.03418575|0.5, 0.84657359, 0.96668684, 0.9944389|
|1000|0.25|0.14978314|0.21182035|0.14464115|0.06351821|0.25, 0.59657359, 0.8368001, 0.94780831|
|1000|0.5|0.34928714|0.37767376|0.213639|0.08261499|0.5, 0.84657359, 0.96668684, 0.9944389|
|10000|0.25|0.14251943|0.23032317|0.18361986|0.09606684|0.25, 0.59657359, 0.8368001, 0.94780831|
|10000|0.5|0.36583565|0.43942716|0.2836088|0.12851823|0.5, 0.84657359, 0.96668684, 0.9944389|
|100000|0.25|0.16456341|0.27900742|0.23794286|0.13556424|0.25, 0.59657359, 0.8368001, 0.94780831|
|100000|0.5|0.39084815|0.49367821|0.3426461|0.17048097|0.5, 0.84657359, 0.96668684, 0.9944389|
|1000000|0.25|0.17464357|0.30920961|0.27844718|0.16929845|0.25, 0.59657359, 0.8368001, 0.94780831|
|1000000|0.5|0.40602991|0.53282288|0.38995188|0.20746197|0.5, 0.84657359, 0.96668684, 0.9944389|

Sem merge, PR, build remoto solicitado ou despesa externa iniciada. Commit [skip ci]. Publicação e igualdade textual verificadas após a atualização sem force, se bem-sucedida. Main e upstream preservadas. Legendre e RH permanecem em aberto.
