# Etapa 86 — Fronteira ótima de sinal negativo em seis fatores e crivo orientado pelo sinal

12/12/2026. HEAD inicial 5749c53dcf095fb349fd79d8f5d550760e2c6da5. Lidas as etapas 38, 50, 51, 81, 84, 85; comparação com a base indicada cab7e815b196141927deb0db14c96c5bd9d8a7af confirmou 59 commits à frente, antes desta rodada. A etapa 50 dá uma condição para o sinal POSITIVO em função do maior primo; aqui obtemos uma condição ótima para o sinal NEGATIVO no setor seis, em função do menor primo, com cota quantitativa pontual. Independente de RH e dos lemas internos 65/77; usa a forma de crivo demonstrada na etapa 84. Não se reivindica originalidade científica.

## 1. Identidade exata e cota afiada do coeficiente negativo

Conserve X=n², H=2n+1, W(t)=30v²(1-v)² com v=(t-X)/H na janela aberta, zero fora. Para t livre de quadrados com seis primos distintos p_1<...<p_6, escreva seus logs ordenados a<=b<=c<=d<=e<=f, T=a+b+c+d+e+f, x=c+d+e-f. Nesta seção c é o terceiro log, NÃO o expoente de rugosidade. Defina A(t)=sum_{h|t} lambda(h)(T-2 log h)_+, e tau(y)=max(0,min(2a,a+b-|y|)). No modelo de pesos positivos vale exatamente

    A = 2[tau(x-2c)+tau(x-2d)+tau(x-2e)-tau(x)].              (1)

Prova: pela complementação dos seis índices, A é metade da soma alternada de |T-2 log h|. Agrupando os dois menores pesos dá sum_{S subset {c,d,e,f}} (-1)^|S| tau(c+d+e+f-2sum S), pois a segunda diferença de |.| dividida por 2 é tau. O vazio e o conjunto completo contribuem zero. Cada singleton diferente de f tem argumento >= a+b (os outros dois pesos além de f são >= b, e f>=o singleton). Logo os únicos termos de cardinalidade 1/3 possivelmente não nulos são f e seu complemento, com sinal negativo. Os seis pares agrupados por complementação dão os três termos positivos de (1), cada um duas vezes.

Em particular A^-:=max(0,-A)<=4a. Se x>=c, então |x-2c|<=|x|, de modo que tau(x-2c)>=tau(x), e A>=0. Portanto

    A<0 => f>d+e.                                            (2)

Ponha E=T-(15/2)a. A afirmação mais forte é

    0<= A^- <= min(4a, 8 E_+).                              (3)

Para E>=a/2 isso segue de A^-<=4a. Suponha E<a/2. Como T=a+b+2(c+d+e)-x, temos x>=8a-T=a/2-E>0. Se x>=c já terminamos. Caso 0<=x<c, para r em {c,d,e} temos |x-2r|=2r-x. Ademais

    a+b+x-2r=2(a+b)+2sum_{s in {c,d,e}, s!=r} s -T
              >= 8a-T=a/2-E.

Logo tau(x-2r)>=min(2a,a/2-E). Enquanto isso tau(x)<=max(0,a+b-x)=max(0,T-2(c+d+e))<=max(0,3a/2+E). Se E<=0, o primeiro limite é >=a/2 para cada r e o segundo <=3a/2, dando A>=0. Se 0<E<a/2, (1) fornece A^-<=2[(3a/2+E)-3(a/2-E)]=8E. Isso prova (3), inclusive sinais e casos de fronteira.

Consequência exata física:

    A(t)<0 =>  p_1^15 < t²  e  p_6 > p_4 p_5.              (4)

O primeiro limiar é ótimo no modelo positivo. Para a=b=c=d=e=s>0, f=(5/2)s+h com 0<h<=s/2, tem-se T=(15/2)s+h e A=-8h. Portanto ambos os fatores 8 e 15/2 em (3) são atingidos no modelo. O limiar de expoente 4/15 também é afiado como condição universal de sinal para primos distintos: fixe 0<eta<1/2, escolha cinco primos distintos em [Y,2Y] e um em [Y^(5/2+eta),2Y^(5/2+eta)], via PNT. Divida seus logs por log Y e use continuidade de (1). Para Y grande A<0, e na janela n=floor(sqrt(t)) o expoente log(p_1)/log n tende a 2/(15/2+eta). Deixe eta descer a zero DEPOIS do limite em Y. Isso mostra que qualquer corte fixo inferior a 4/15 pode admitir termos negativos em alguma janela, não uma cota inferior para sua massa em todas as janelas.

## 2. Cota pontual da massa negativa

Seja N_6(n,z;Q)=sum W(t) A(t)^- sobre a janela, t livre de quadrados com seis fatores, P^-(t)>z e (t,Q)=1. Escreva B_n=2 log(n+1) e defina

    g_n(p)=min(1, 2(B_n-(15/2)log p)_+/log p).

Por (3), A^-<=4 log p g_n(p), p=P^-(t). Há quatro divisores h=p*r, r em {p_2,p_3,p_4,p_5}, que satisfazem hp<=sqrt(t): o complemento contém p_6>=r e três primos >=p, de modo que t>=p^4 r². Todos os fatores de t/h são >p. Assim, por positividade,

    N_6 <= sum_{z<p<r, p²r<=n+1} log p g_n(p)
                       sum_{v:P^-(v)>p} W(prv).             (5)

As somas externas são sobre primos; o filtro Q pode ser descartado somente nessa majorante não negativa. A multiplicidade QUATRO é assegurada diretamente, sem hipótese sobre distribuição de primos.

Aplique o crivo da etapa 84 com D=floor(p^alpha), 0<alpha<1/2, ao cofator v em cada supernível intervalar de W. A forma quadrática tem mínimo 1/G(D), G(D)=sum_{k<=D}mu²(k)/phi(k)=log D+O(1), com pesos de módulo <=1. O erro de múltiplos é O(D²); integrar os superníveis dá H/(pr G(D))+O(p^(2alpha)). Como 0<=g_n<=1, resulta uniformemente em n>=2,z>=2,Q,

    N_6/H <= [1/alpha+O_alpha(1/log z)]
            sum_{z<p<r, p²r<=n+1} g_n(p)/(pr)
            + O_alpha(z^(2alpha-1)log(2z)).                 (6)

Para o erro, agrupe p em [P,2P), e conte h=pr<= (n+1)/P. Cada h determina p e r unicamente; a faixa custa O((n+1)P^(2alpha-1)log(2P)). A soma diádica converge após dividir por H. As constantes podem ser tomadas positivas, independentes de Q. Esta é uma cota pontual real e admite z variável; a fórmula integral seguinte é apenas para expoente FIXO.

## 3. Limite superior com suporte restrito e comparação

Para rho>0 fixo, z=n^rho, ponha g(u)=min(1,(4-15u)_+/u). Então g_n(p)->g(log p/log n) uniformemente no compacto u>=rho e u<=1, pois B_n/log n=2+o(1). Pelo teorema de Mertens (ou soma parcial de sum_{p<=x} log p/p=log x+O(1)), a medida de recíprocos de primos com coordenada log p/log n converge a du/u nos compactos positivos. Produto das duas medidas, fronteiras de medida zero, diagonal de massa o(1), e log(n+1)/log n->1 justificam o limite da soma em (6). Tome alpha->1/2 somente DEPOIS do limsup em n. Obtemos

    limsup_{n->infinito} sup_Q N_6(n,n^rho;Q)/H
      <= 2 integral_rho^(4/15) g(u) log((1-2u)/u) du/u,      (7)

com integral zero para rho>=4/15. Com efeito, a região r>p, p²r<=n+1 corresponde a u<v<=1-2u, e g(u)=0 para u>=4/15. A etapa 85 para o setor seis inteiro dava 6 J_3(rho)=6 integral_rho^(1/3) log((1-2u)/u) du/u (zero para rho>=1/3). A nova cota para a PARTE NEGATIVA é no máximo um terço desse majorante e é exatamente zero no limite para rho>=4/15, não apenas na fronteira geométrica 1/3. Na aproximação rho subindo a 4/15, o integrando decai linearmente e o majorante é O((4/15-rho)^2). Em rho=1/4, por exemplo, (7) é <=2 log(16/15) log 2, usando g<=1. Não se confunde a estimativa da parte negativa com uma cota absoluta da contribuição de seis fatores.

Na fronteira exata rho=4/15, há ainda uma estimativa elementar efetiva SEM crivo: se p>n^(4/15), (3) dá A^-<=16 log(1+1/n)<=16/n. Como W<=15/8 e há menos que H inteiros na janela, N_6/H<=30/n. Para rho>4/15 a massa negativa é identicamente zero para n suficientemente grande, pois p>(n+1)^(4/15). Para qualquer n, impor p>=(n+1)^(4/15) basta para A>=0.

## 4. Fontes, testes executados e alcance

Fonte primária conferida visualmente: A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), pp.305–313, p.305, equações (1.1) e (1.4), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf. A passagem para a medida de recíprocos decorre diretamente de soma parcial de (1.4), com erro O(1/(rho log n)) em intervalos fixos de expoentes. Referência contextual: F. Mertens, Ueber einige asymptotische Gesetze der Zahlentheorie, J. reine angew. Math. 77 (1874), 289–338, https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/ (registro, não fac-símile integral). A. Selberg, The General Sieve-Method and its Place in Prime Number Theory, ICM 1950, pp.286–292, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 (texto inicial recuperado, abertura direta e screenshot falharam; a forma específica está demonstrada na etapa 84). EKR, p.313, https://www.renyi.hu/~p_erdos/1961-07.pdf, conferido visualmente para comparação com etapa 85, mas não necessário à nova prova de multiplicidade em seis fatores.

Executado efetivamente o corpo run de six_factor_negative_support_test.js em V8 antes da publicação d0550a4f20f437edecbec50057611facace1ab3a. Resultado:

    {"integerVectors":102272,"negativeVectors":5632,"sharpVectors":1325,"physicalWindows":41,"windowIntegers":82000,"physicalSextuples":2682,"negativePhysical":26,"exactDivisorTerms":85824,"goodPairChecks":10728}

Os vetores inteiros incluem todos os seis pesos ordenados em 1..18 e 1325 casos da família de otimalidade. Para produtos físicos (41 janelas n=200,240,...,1800 e 2505 sextuplas adicionais), a comparação dos divisores com sqrt(t) é feita por produto inteiro; exp(A) é representado como razão exata de BigInts. As desigualdades (3) e (4) sobre A<0 são testadas comparando produtos inteiros, inclusive den*p^60<=num*t^8. Nenhuma comparação de logaritmos flutuantes foi usada nesses testes. As sextuplas adicionais podem repetir-se; são configurações examinadas, não uma contagem de inteiros distintos. O experimento não verifica a assíntota de crivo, nem prova a otimalidade física para todas as janelas. Não houve execução separada em Node, Lean ou revisão independente.

Decisão: estudar separadamente o SINAL negativo, em vez de novamente melhorar a cota absoluta por número de fatores. O ganho é uma fronteira de sinal estrita, ótima como condição universal no modelo de pesos, e uma majorante pontual de compensação negativa para seis fatores. O resultado não elimina o setor positivo de seis fatores, não transporta o corte extremamente pequeno de 79–81 à região de alta rugosidade, não melhora os quadrados próprios, nem resolve E_Q/H<2. Para a próxima investigação, usar o suporte (4) para restringir a compensação negativa em padrões que incluam os dois maiores fatores, sem pressupor controle de suas marginais pela etapa 77. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
