# Etapa 179 — Sobreposição exata no setor seis com par longo

16/12/2026. HEAD inicial 84368326908806bed71af1862d173fefb89f4132 (178); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral (181 à frente, zero atrás). Relidas 38, 50, 86–87, 93–95, 141–142, 145, 148, 151 e 175–178; guia privado 0.0.7 consultado. Mudança deliberada: parar de calibrar a região de seis fatores TODOS os pares curtos e tratar uma região disjunta, com produto dos dois maiores acima da raiz. Sem reivindicação de prioridade.

## 1. Perfil unilateral exato

Sejam 0<a<=b<=c<=d<=e<=f os logs de seis primos distintos (ou pesos artificiais), L sua soma e A=sum_S (-1)^|S| (L-2sum_S)_+. Suponha e+f>=a+b+c+d. Ponha g=f-e>=0, h=d-c, j=c+d, tau(x)=max(0,min(2a,a+b-|x|)). A identidade da 86, reobtida agrupando as duas menores coordenadas e emparelhando os quatro índices restantes, dá A=2[tau(x-2c)+tau(x-2d)+tau(x-2e)-tau(x)], x=c+d-g. Como x-2e=c+d-e-f<=-a-b, a terceira parcela positiva é zero. Logo

    A=K(g)=2[tau(g-h)+tau(g+h)-tau(g-j)].                  (1)

A condição do par longo é essencial; não usamos a fórmula de triplas da 175 fora de seu domínio. Em particular A_+<=8a (contra a cota universal 12a). Se g>=a+b+h, então A<=0. O perfil K é definido para todo g>=0, mesmo sem fixar e; sua identificação com A exige a hipótese acima.

A integral de tau em R é 4ab. Por simetria, as duas translações de centros h,-h somam integral 4ab na semirreta g>=0. Como j>=a+b, a translação de centro j tem integral 4ab na mesma semirreta. Assim integral_0^infty K(g) dg=0. Este é cancelamento GEOMÉTRICO da área, não cancelamento de pares de primos numa janela.

Defina u=2(a+b-c)_+, v=2(a+b-d)_+, u>=v>=0. A sobreposição exata é

    O(u,v)=u²/4,                                 se u>=2v;
           (u²+v²)/2-(u+v)²/6,                  se u<2v.

Então

    integral_0^infty K(g)_+ dg = integral_0^infty (-K(g))_+ dg
                              = 8ab-2O(u,v).                 (2)

Prova: antes de g0=j-a-b, o terceiro trapézio é zero. Escreva y=g-g0>=0. Como g0-h=2c-a-b>=b-a, ambas as parcelas positivas, na faixa em que ainda podem ser não nulas, estão nas rampas descendentes: (u-y)_+ e (v-y)_+. A sobreposição só existe para y<u<=2a, antes do platô do terceiro trapézio, que ali vale y. Portanto O=integral_0^u min(y,(u-y)_++(v-y)_+)dy. Se u>=2v, o cruzamento é y=u/2; integrar y até esse ponto e u-y depois dá u²/4. Se u<2v, o cruzamento é (u+v)/3<=v; integrar y antes e as duas rampas depois dá a segunda fórmula. Subtrair a sobreposição da área positiva antes do cancelamento prova (2); igualdade de áreas positiva e negativa segue da integral assinada zero. O desconto é estrito sse c<a+b. Na configuração a=b=c=d, O=4a²/3, e a área positiva é 16a²/3, redução de 1/3 frente a 8a². Se c>=a+b, as regiões não se sobrepõem e o limite 8ab é atingido. Não se afirma que pesos iguais correspondam a primos distintos.

## 2. Transferência a uma cota pontual

H=2n+1, N=n+1, W(t)=30z²(1-z)² para z=(t-n²)/H no interior da janela. Seja C qualquer conjunto de produtos D=p1 p2 p3 p4 de quatro primos distintos ordenados, D<=n^(1/100). Denote por M_C^+ a soma W(t)A(t)_+ dos t=D p q, n²<t<N², p4<p<q primos, D em C, (t,Q)=1. Os logs a,b,c,d são os quatro de D. O par pq é automaticamente longo para n grande, pois pq>n²/D>D. A contribuição é zero quando g=log(q/p)>=log D, pela (1); assim nos termos positivos p>n/D e p<N/sqrt D.

Retome a demonstração de 93(3), não apenas sua cota com constante implícita. Para qualquer subintervalo I contido em (n/D,N/sqrt D), e subintervalo J da janela de comprimento l, o mesmo cálculo de pisos e a expansão do crivo bidimensional de Selberg dão

    #{p,q primos: p in I, Dpq in J}
       <= l int_I dp/p / (D G2(B)) + O(n^(17/20) log^5(2n)),    (3)

onde B=floor(n^(1/20)), G2(B)=sum_{r<=B} mu²(r) prod_{s|r} (2/s-1/s²)/(1-2/s+1/s²)=(1/2)log² B+O(log(2B)); o produto é sobre primos. Requer p,q>B, o que é automático no domínio para n grande. A extensão a I arbitrário preserva a prova: erro harmônico O(l/(D inf I))=O(1), blocos diádicos P>=n/(2D), P<=N. Para l1,l2<=B², a fase kT/(D l1 l2 j) em j~P/l1 tem segunda derivada comparável a kT l1²/(D l2 P³); v.d. Corput II dá O(sqrt(kn)+n^(.555)/sqrt(k)). Com corte n^(.25), Erdős–Turán dá O(n^.75 log(2n)) após os blocos; expandir os pesos de módulo <=1 do crivo custa B² log^4(2n), exatamente como 93. Nenhuma assíntota de pares primos foi suposta. Fonte primária conferida visualmente nesta rodada: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), p.374, Teorema III, https://users.renyi.hu/~p_erdos/1948-02.pdf . A demonstração de Selberg/G2 da 93 foi relida, não auditada independentemente.

Congele g*=max(0,log(n²/(D p²))). Para t na janela, |g-g*|<=2log(N/n), logo |K(g)_+-K(g*)_+|<=12log(N/n) (Lipschitz 6). O erro normalizado, somado sobre TODOS os produtos físicos (representação única), é O(1/n), pois W<=15/8. A função K(g*)_+ tem número absoluto limitado de intervalos em cada supernível, por ser composição monótona de função linear por partes de número fixo de segmentos, e altura <=8a. Integre (3) nos superníveis de W e de K(g*)_+. A integral de comprimentos dos superníveis de W é H. A mudança g=log(n²/(D p²)) dá |dp/p|=dg/2; a porção g<0 tem comprimento <=2log(N/n) e custo O(a/n). Por (2),

    M_C^+/H <= 1/G2(B) sum_{D in C} (4ab-O(u,v))/D
                    + O(n^(-7/50) log^6(2n)).                 (4)

De fato o resto por D antes de dividir por H é O(a n^.85 log^5 n), com a<=log n; há <=n^.01 valores D, e o expoente agregado é .85+.01-1=-.14. A fronteira O(sum_D a/(n D G2(B)))=O(1/n), pela soma harmônica sobre todos os inteiros D e G2(B)~log² n/800. Descartamos Q e a ordenação apenas no majorante não negativo, sem duplicar produtos na soma original. (4) é pontual, uniforme em C e Q, sem RH, sob a entrada de crivo da 93. O desconto O é não negativo e estrito se c<a+b; trata-se de ganho no termo principal certificado em forma simbólica, não de uma avaliação decimal da massa observada. A 151 usava sobreposição de TRÊS âncoras para norma absoluta; aqui são quatro âncoras com exatamente dois primos restantes e preservamos a área unilateral completa. Não se soma (4) à 178 como se cobrisse o complemento inteiro: D>n^.01 continua fora.

## 3. Evidências executadas

Corpo run de long_pair_overlap_179.js executado duas vezes em V8; saídas coincidentes:
{"quartets":17550,"identity":164024,"strict":9464,"separated":8086,"rootChecks":9058,"physical":400,"physicalPositive":200,"physicalNegative":200}
Enumeração exata de 17550 quádruplas inteiras ordenadas, todos os pontos de quebra da função K (e raízes em coordenadas escaladas por 6); integração da função linear por partes por trapézios com inteiros pequenos, verificando a área assinada e a área positiva em unidades 1/72. As 164024 comparações com a soma direta de 64 subconjuntos incluem empates de pesos. Os testes físicos usam 400 produtos de seis primos, primalidade por divisão de teste, comparação de exp(A) com exp(K) por razões BigInt exatas; a seleção dos primos pode usar Number, mas as comparações são exatas. Os testes não verificam o crivo ou a assíntota.

## 4. Decisão e limites

A geometria do par longo tem área assinada zero e duas lobas que se compensam apenas na medida contínua dp/p; uma estimativa bilateral de primos seria necessária para transportar diretamente esse zero à soma assinada. A estimativa pontual (4) usa somente crivo superior e preserva o desconto sem supor tal cancelamento. Não há controle novo do par longo geral com D>n^.01, de R_Q, cota global E_Q/H<2, Lean ou auditoria externa. Legendre e RH permanecem em aberto. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
